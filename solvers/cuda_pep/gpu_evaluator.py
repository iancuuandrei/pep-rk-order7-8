r"""
Vectorized Batched Float64 PyTorch CUDA Evaluator for Explicit PEP(s, p, q) RK Methods.

Reads the SHA-256 locked D:\pep-rk-arena\referee\tables_order8.json (read-only!)
and compiles the exact 85-tree (q=7) or 200-tree (q=8) Butcher & Celledoni modified-equation
DAG into order-level GPU tensor operations:
  - Order-level forward-mode AD for Butcher elementary weights u(tau) and du/dx
  - Exact 7-step block-backward triangular solve over the modified-equation Jacobian L(v)
    to form J = d(res)/dx without ever materializing (B, M_mod, n_vars)!
  - Ultra-fast residual-only path for LM step acceptance & line search
  - Differentiable stability polynomial R(z) = sum alpha_k z^k and imaginary-axis
    expansion |R(iy)|^2 - 1 = sum d_m y^{2m} with exact analytical Jacobians.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import torch

ARENA_ROOT = Path(__file__).resolve().parent.parent.parent
TABLES_PATH = ARENA_ROOT / "referee" / "tables_order8.json"

_TABLES_CACHE: Optional[dict] = None


def load_tables_readonly() -> dict:
    global _TABLES_CACHE
    if _TABLES_CACHE is None:
        with TABLES_PATH.open("r", encoding="utf-8") as f:
            _TABLES_CACHE = json.load(f)
    return _TABLES_CACHE


def _pow_and_deriv(
    z: torch.Tensor, pw: torch.Tensor, pm1: torch.Tensor, pw_f: torch.Tensor, zero_mask: torch.Tensor
) -> Tuple[torch.Tensor, torch.Tensor]:
    """
    Compute (z^pw, pw * z^(pw-1)) safely for integer exponents pw >= 0,
    handling pw == 0 (val=1, deriv=0) and z == 0 without NaNs.
    """
    # For pw == 0, pm1 == 0, z^0 == 1.0 in IEEE/CUDA even for z == 0.0
    z_pm1 = torch.pow(z, pm1)
    val = torch.where(zero_mask, torch.ones_like(z), z_pm1 * z)
    deriv = torch.where(zero_mask, torch.zeros_like(z), pw_f * z_pm1)
    return val, deriv


def _pow_only(z: torch.Tensor, pw: torch.Tensor, zero_mask: torch.Tensor) -> torch.Tensor:
    return torch.where(zero_mask, torch.ones_like(z), torch.pow(z, pw))


class GPUBSeriesEvaluator:
    """
    Batched float64 GPU evaluator for PEP(s, p, q) residuals, exact Jacobians,
    and stability polynomials.
    """

    def __init__(
        self,
        s: int,
        p: int,
        q: int,
        device: str | torch.device = "cuda",
        chunk_top_order: int = 32,
    ) -> None:
        assert 1 <= p <= q <= 8, f"Expected 1 <= p <= q <= 8, got p={p}, q={q}"
        assert s >= 2, f"Expected s >= 2, got s={s}"
        self.s = s
        self.p = p
        self.q = q
        self.device = torch.device(device)
        self.dtype = torch.float64
        self.n_A = s * (s - 1) // 2
        self.n_vars = s * (s + 1) // 2
        self.b_offset = self.n_A
        self.chunk_top_order = chunk_top_order

        tables = load_tables_readonly()
        trees = tables["trees"]
        mod_terms = tables["mod_eq_terms"]

        self.n_trees = sum(1 for t in trees if t["order"] <= q)
        self.n_trees_prev = sum(1 for t in trees if t["order"] <= q - 1)

        # Unpacking indices for strictly lower-triangular A
        rows, cols, vidx = [], [], []
        idx = 0
        for i in range(1, s):
            for j in range(i):
                rows.append(i)
                cols.append(j)
                vidx.append(idx)
                idx += 1
        self.row_idx = torch.tensor(rows, dtype=torch.long, device=self.device)
        self.col_idx = torch.tensor(cols, dtype=torch.long, device=self.device)
        self.var_idx = torch.tensor(vidx, dtype=torch.long, device=self.device)

        # Precompile order-level Butcher tree structures (r = 1..q)
        self.order_ranges: Dict[int, Tuple[int, int]] = {}
        self.child_specs: Dict[int, dict] = {}
        self.mod_specs: Dict[int, dict] = {}

        all_mod_idx: List[List[int]] = []
        all_mod_pw: List[List[int]] = []
        all_mod_coeff: List[float] = []
        all_mod_tree: List[int] = []

        for r in range(1, q + 1):
            idxs = tables["order_slices"][str(r)]
            start_r, end_r = idxs[0], idxs[-1] + 1
            assert idxs == list(range(start_r, end_r))
            self.order_ranges[r] = (start_r, end_r)
            if r == 1:
                continue

            # Butcher child multiplicities (padded to 3)
            c_idx_list = []
            c_pw_list = []
            k_max_c = 0
            for ti in range(start_r, end_r):
                mults = trees[ti]["child_mults"]
                k_max_c = max(k_max_c, len(mults))
                row_i = [0, 0, 0]
                row_p = [0, 0, 0]
                for k, (ci, pw) in enumerate(mults):
                    row_i[k] = ci
                    row_p[k] = pw
                c_idx_list.append(row_i)
                c_pw_list.append(row_p)

            c_idx_t = torch.tensor(c_idx_list, dtype=torch.long, device=self.device)
            c_pw_t = torch.tensor(c_pw_list, dtype=torch.long, device=self.device)
            self.child_specs[r] = {
                "start": start_r,
                "end": end_r,
                "T": end_r - start_r,
                "K": k_max_c,
                "idx": c_idx_t,
                "pw": c_pw_t,
                "pm1": (c_pw_t - 1).clamp(min=0),
                "pw_f": c_pw_t.to(self.dtype),
                "zero_mask": (c_pw_t == 0),
            }

            # Modified-equation terms for order r (padded to 3)
            m_idx_list = []
            m_pw_list = []
            m_coeff_list = []
            m_local_list = []
            k_max_m = 0
            for ti in range(start_r, end_r):
                local_t = ti - start_r
                for term in mod_terms[ti]:
                    facs = term["factors"]
                    k_max_m = max(k_max_m, len(facs))
                    row_i = [0, 0, 0]
                    row_p = [0, 0, 0]
                    for k, (tj, pw) in enumerate(facs):
                        row_i[k] = tj
                        row_p[k] = pw
                    c_val = float(term["num"]) / float(term["den"])
                    m_idx_list.append(row_i)
                    m_pw_list.append(row_p)
                    m_coeff_list.append(c_val)
                    m_local_list.append(local_t)

                    all_mod_idx.append(row_i)
                    all_mod_pw.append(row_p)
                    all_mod_coeff.append(c_val)
                    all_mod_tree.append(ti)

            m_idx_t = torch.tensor(m_idx_list, dtype=torch.long, device=self.device)
            m_pw_t = torch.tensor(m_pw_list, dtype=torch.long, device=self.device)
            m_coeff_t = torch.tensor(m_coeff_list, dtype=self.dtype, device=self.device)
            m_local_t = torch.tensor(m_local_list, dtype=torch.long, device=self.device)

            # Build (M_r, T_r) aggregation matrix for fast deterministic matmul accumulation
            M_r = len(m_local_list)
            T_r = end_r - start_r
            agg_mat = torch.zeros((M_r, T_r), dtype=self.dtype, device=self.device)
            agg_mat[torch.arange(M_r, device=self.device), m_local_t] = m_coeff_t

            self.mod_specs[r] = {
                "start": start_r,
                "end": end_r,
                "T": T_r,
                "M": M_r,
                "K": k_max_m,
                "idx": m_idx_t,
                "pw": m_pw_t,
                "zero_mask": (m_pw_t == 0),
                "coeff": m_coeff_t,
                "local_t": m_local_t,
                "agg_mat": agg_mat,
            }

        # Combined modified-equation differentiation tables across ALL orders 2..q
        all_idx_t = torch.tensor(all_mod_idx, dtype=torch.long, device=self.device)
        all_pw_t = torch.tensor(all_mod_pw, dtype=torch.long, device=self.device)
        all_coeff_t = torch.tensor(all_mod_coeff, dtype=self.dtype, device=self.device)
        all_tree_t = torch.tensor(all_mod_tree, dtype=torch.long, device=self.device)
        self.all_mod_idx = all_idx_t
        self.all_mod_pw = all_pw_t
        self.all_mod_pm1 = (all_pw_t - 1).clamp(min=0)
        self.all_mod_pw_f = all_pw_t.to(self.dtype)
        self.all_mod_zero = (all_pw_t == 0)
        self.all_mod_coeff = all_coeff_t

        # Precompute active term indices and flat (i * n_trees + j) indices into L(v)
        self.L_scatter: List[Tuple[torch.Tensor, torch.Tensor]] = []
        for k in range(3):
            act = torch.nonzero(all_pw_t[:, k] > 0, as_tuple=False).squeeze(-1)
            flat_ij = all_tree_t[act] * self.n_trees + all_idx_t[act, k]
            self.L_scatter.append((act, flat_ij))

        # Build exact equation spec matching arena/polisher.py
        cl_idxs: List[int] = []
        cl_targets: List[float] = []
        for r in range(1, p + 1):
            for ti in tables["order_slices"][str(r)]:
                cl_idxs.append(ti)
                cl_targets.append(1.0 / float(trees[ti]["gamma"]))

        pep_rows: List[List[float]] = []
        for r in range(p + 1, q + 1):
            ep_r = tables["ep_by_order"][str(r)]
            for row_info in ep_r["annihilator_sparse"]:
                sp = row_info["w_sparse"]
                norm_sq = sum(c * c for _, c in sp)
                inv_norm = 1.0 / math.sqrt(norm_sq)
                row_w = [0.0] * self.n_trees
                for ti, coeff in sp:
                    row_w[ti] += (float(coeff) / float(trees[ti]["sigma"])) * inv_norm
                pep_rows.append(row_w)

        self.m_cl = len(cl_idxs)
        self.m_pep = len(pep_rows)
        self.m_eq = self.m_cl + self.m_pep
        self.cl_tree_idxs = torch.tensor(cl_idxs, dtype=torch.long, device=self.device)
        self.cl_targets = torch.tensor(cl_targets, dtype=self.dtype, device=self.device)
        self.W_pep = torch.tensor(pep_rows, dtype=self.dtype, device=self.device)  # (m_pep, n_trees)
        self.W_pep_T = self.W_pep.T.contiguous()  # (n_trees, m_pep)

        # Precompute vectorized stability matrix gather indices for M_stab (s, s+1):
        # M_stab[b, m_idx, j] = 2 * (-1)^(j - (m_idx+1)) * alpha[b, 2*(m_idx+1) - j] if in [0..s] else 0
        # By Euler's theorem (degree 2): d = 0.5 * M_stab @ alpha, dd = M_stab @ dalpha!
        k_idx = np.zeros((s, s + 1), dtype=np.int64)
        k_coeff = np.zeros((s, s + 1), dtype=np.float64)
        for m_idx in range(s):
            m = m_idx + 1
            for j in range(s + 1):
                k = 2 * m - j
                if 0 <= k <= s:
                    k_idx[m_idx, j] = k
                    k_coeff[m_idx, j] = 2.0 if ((j - m) % 2 == 0) else -2.0
        self.stab_k_idx = torch.tensor(k_idx, dtype=torch.long, device=self.device)
        self.stab_k_coeff = torch.tensor(k_coeff, dtype=self.dtype, device=self.device)

        # Leading imaginary stability index m0 (1-indexed: m0 = floor(q/2) + 1 -> 0-indexed m0-1)
        # For q=7: d_1=d_2=d_3=0 -> leading is d_4 (m=4, y^8)
        # For q=8: d_1=d_2=d_3=d_4=0 -> leading is d_5 (m=5, y^10)
        self.leading_m = (q // 2) + 1  # 1-indexed m in 1..s

    def unpack_batch(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """Unpack (B, n_vars) -> A (B, s, s) strictly lower triangular, b (B, s)."""
        B = x.shape[0]
        A = torch.zeros((B, self.s, self.s), dtype=self.dtype, device=x.device)
        A[:, self.row_idx, self.col_idx] = x[:, : self.n_A]
        b = x[:, self.b_offset :]
        return A, b

    @torch.no_grad()
    def eval_residual(self, x: torch.Tensor) -> torch.Tensor:
        """
        Ultra-fast batched residual-only evaluation (B, n_vars) -> (B, m_eq).
        Matches arena/polisher.py eval_residual_and_jacobian_f64 to < 1e-14.
        """
        B = x.shape[0]
        A, b = self.unpack_batch(x)
        A_T = A.transpose(1, 2)
        b_col = b.unsqueeze(-1)

        Aphi = torch.empty((B, self.n_trees_prev, self.s), dtype=self.dtype, device=x.device)
        u = torch.empty((B, self.n_trees), dtype=self.dtype, device=x.device)

        # Order 1 (tree 0)
        Aphi[:, 0, :] = A.sum(dim=-1)
        u[:, 0] = b.sum(dim=-1)

        # Orders 2..q
        for r in range(2, self.q + 1):
            sp = self.child_specs[r]
            s_r, e_r = sp["start"], sp["end"]
            K = sp["K"]
            z = Aphi[:, sp["idx"][:, :K], :]  # (B, T_r, K, s)
            f = _pow_only(
                z,
                sp["pw"][:, :K].unsqueeze(0).unsqueeze(-1),
                sp["zero_mask"][:, :K].unsqueeze(0).unsqueeze(-1),
            )
            if K == 1:
                phi_r = f[:, :, 0, :]
            elif K == 2:
                phi_r = f[:, :, 0, :] * f[:, :, 1, :]
            else:
                phi_r = f[:, :, 0, :] * f[:, :, 1, :] * f[:, :, 2, :]

            u[:, s_r:e_r] = torch.bmm(phi_r, b_col).squeeze(-1)
            if r < self.q:
                Aphi[:, s_r:e_r, :] = torch.bmm(phi_r, A_T)

        # Modified equation v (order by order)
        v = torch.empty((B, self.n_trees), dtype=self.dtype, device=x.device)
        v[:, 0] = u[:, 0]
        for r in range(2, self.q + 1):
            ms = self.mod_specs[r]
            s_r, e_r = ms["start"], ms["end"]
            K = ms["K"]
            zv = v[:, ms["idx"][:, :K]]  # (B, M_r, K)
            fv = _pow_only(
                zv,
                ms["pw"][:, :K].unsqueeze(0),
                ms["zero_mask"][:, :K].unsqueeze(0),
            )
            if K == 1:
                mon = fv[:, :, 0]
            elif K == 2:
                mon = fv[:, :, 0] * fv[:, :, 1]
            else:
                mon = fv[:, :, 0] * fv[:, :, 1] * fv[:, :, 2]
            acc_r = mon @ ms["agg_mat"]  # (B, T_r)
            v[:, s_r:e_r] = u[:, s_r:e_r] - acc_r

        res_cl = u[:, self.cl_tree_idxs] - self.cl_targets.unsqueeze(0)
        res_pep = v @ self.W_pep_T
        return torch.cat([res_cl, res_pep], dim=1)

    @torch.no_grad()
    def eval_residual_and_jacobian(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Exact batched residual (B, m_eq) and analytical Jacobian (B, m_eq, n_vars).
        Uses order-level forward-mode AD for du/dx and exact 7-step block-backward
        solve over L(v) for J_pep = W_pep (I + L(v))^{-1} du.
        """
        B = x.shape[0]
        s = self.s
        nv = self.n_vars
        A, b = self.unpack_batch(x)
        A_T = A.transpose(1, 2)
        b_col = b.unsqueeze(-1)

        Aphi = torch.empty((B, self.n_trees_prev, s), dtype=self.dtype, device=x.device)
        dAphi = torch.zeros((B, self.n_trees_prev, s, nv), dtype=self.dtype, device=x.device)
        u = torch.empty((B, self.n_trees), dtype=self.dtype, device=x.device)
        du = torch.zeros((B, self.n_trees, nv), dtype=self.dtype, device=x.device)

        # Order 1 (tree 0): phi_0 = 1, dphi_0 = 0
        Aphi[:, 0, :] = A.sum(dim=-1)
        dAphi[:, 0, self.row_idx, self.var_idx] = 1.0
        u[:, 0] = b.sum(dim=-1)
        du[:, 0, self.b_offset :] = 1.0

        # Orders 2..(q-1): compute phi, dphi, Aphi, dAphi, u, du
        for r in range(2, self.q):
            sp = self.child_specs[r]
            s_r, e_r, T_r, K = sp["start"], sp["end"], sp["T"], sp["K"]
            idx_k = sp["idx"][:, :K]  # (T_r, K)
            z = Aphi[:, idx_k, :]  # (B, T_r, K, s)
            f, df = _pow_and_deriv(
                z,
                sp["pw"][:, :K].unsqueeze(0).unsqueeze(-1),
                sp["pm1"][:, :K].unsqueeze(0).unsqueeze(-1),
                sp["pw_f"][:, :K].unsqueeze(0).unsqueeze(-1),
                sp["zero_mask"][:, :K].unsqueeze(0).unsqueeze(-1),
            )
            if K == 1:
                phi_r = f[:, :, 0, :]
                w0 = df[:, :, 0, :]
                dphi_r = w0.unsqueeze(-1) * dAphi[:, idx_k[:, 0], :, :]
            elif K == 2:
                f0, f1 = f[:, :, 0, :], f[:, :, 1, :]
                phi_r = f0 * f1
                w0 = f1 * df[:, :, 0, :]
                w1 = f0 * df[:, :, 1, :]
                dphi_r = (
                    w0.unsqueeze(-1) * dAphi[:, idx_k[:, 0], :, :]
                    + w1.unsqueeze(-1) * dAphi[:, idx_k[:, 1], :, :]
                )
            else:
                f0, f1, f2 = f[:, :, 0, :], f[:, :, 1, :], f[:, :, 2, :]
                phi_r = f0 * f1 * f2
                w0 = (f1 * f2) * df[:, :, 0, :]
                w1 = (f0 * f2) * df[:, :, 1, :]
                w2 = (f0 * f1) * df[:, :, 2, :]
                dphi_r = (
                    w0.unsqueeze(-1) * dAphi[:, idx_k[:, 0], :, :]
                    + w1.unsqueeze(-1) * dAphi[:, idx_k[:, 1], :, :]
                    + w2.unsqueeze(-1) * dAphi[:, idx_k[:, 2], :, :]
                )

            # u_r and du_r
            u[:, s_r:e_r] = torch.bmm(phi_r, b_col).squeeze(-1)
            # Contract b over stage axis s: (B, s) with (B, T_r, s, nv)
            # Reshape dphi_r via permute -> (B, s, T_r * nv) once for BOTH A@dphi and b@dphi!
            dphi_perm = dphi_r.transpose(1, 2).reshape(B, s, T_r * nv)
            du_r = torch.bmm(b.unsqueeze(1), dphi_perm).reshape(B, T_r, nv)
            du_r[:, :, self.b_offset :] += phi_r
            du[:, s_r:e_r, :] = du_r

            # Aphi_r and dAphi_r
            Aphi[:, s_r:e_r, :] = torch.bmm(phi_r, A_T)
            dAphi_r = torch.bmm(A, dphi_perm).reshape(B, s, T_r, nv).transpose(1, 2).contiguous()
            dAphi_r[:, :, self.row_idx, self.var_idx] += phi_r[:, :, self.col_idx]
            dAphi[:, s_r:e_r, :, :] = dAphi_r

        # Top order r = q: only need u_q and du_q (chunked over T_q to keep VRAM compact!)
        sp = self.child_specs[self.q]
        s_q, e_q, T_q, K = sp["start"], sp["end"], sp["T"], sp["K"]
        idx_k = sp["idx"][:, :K]
        z = Aphi[:, idx_k, :]
        f, df = _pow_and_deriv(
            z,
            sp["pw"][:, :K].unsqueeze(0).unsqueeze(-1),
            sp["pm1"][:, :K].unsqueeze(0).unsqueeze(-1),
            sp["pw_f"][:, :K].unsqueeze(0).unsqueeze(-1),
            sp["zero_mask"][:, :K].unsqueeze(0).unsqueeze(-1),
        )
        if K == 1:
            phi_q = f[:, :, 0, :]
            ws = [df[:, :, 0, :]]
        elif K == 2:
            f0, f1 = f[:, :, 0, :], f[:, :, 1, :]
            phi_q = f0 * f1
            ws = [f1 * df[:, :, 0, :], f0 * df[:, :, 1, :]]
        else:
            f0, f1, f2 = f[:, :, 0, :], f[:, :, 1, :], f[:, :, 2, :]
            phi_q = f0 * f1 * f2
            ws = [
                (f1 * f2) * df[:, :, 0, :],
                (f0 * f2) * df[:, :, 1, :],
                (f0 * f1) * df[:, :, 2, :],
            ]

        u[:, s_q:e_q] = torch.bmm(phi_q, b_col).squeeze(-1)

        # Contract b_i * w_k[b, t, i] with dAphi[b, idx_k[t, k], i, v] in chunks of T_q
        du_q = torch.zeros((B, T_q, nv), dtype=self.dtype, device=x.device)
        b_exp = b.unsqueeze(1)  # (B, 1, s)
        ch = self.chunk_top_order
        for t0 in range(0, T_q, ch):
            t1 = min(t0 + ch, T_q)
            acc_chunk = torch.zeros((B, t1 - t0, nv), dtype=self.dtype, device=x.device)
            for k in range(K):
                bw_k = (ws[k][:, t0:t1, :] * b_exp).unsqueeze(2)  # (B, tc, 1, s)
                dap_k = dAphi[:, idx_k[t0:t1, k], :, :]  # (B, tc, s, nv)
                acc_chunk += torch.matmul(bw_k, dap_k).squeeze(2)
            du_q[:, t0:t1, :] = acc_chunk
        du_q[:, :, self.b_offset :] += phi_q
        du[:, s_q:e_q, :] = du_q

        # Modified equation v (order by order)
        v = torch.empty((B, self.n_trees), dtype=self.dtype, device=x.device)
        v[:, 0] = u[:, 0]
        for r in range(2, self.q + 1):
            ms = self.mod_specs[r]
            s_r, e_r, K_m = ms["start"], ms["end"], ms["K"]
            zv = v[:, ms["idx"][:, :K_m]]
            fv = _pow_only(
                zv,
                ms["pw"][:, :K_m].unsqueeze(0),
                ms["zero_mask"][:, :K_m].unsqueeze(0),
            )
            if K_m == 1:
                mon = fv[:, :, 0]
            elif K_m == 2:
                mon = fv[:, :, 0] * fv[:, :, 1]
            else:
                mon = fv[:, :, 0] * fv[:, :, 1] * fv[:, :, 2]
            v[:, s_r:e_r] = u[:, s_r:e_r] - (mon @ ms["agg_mat"])

        # Build strictly lower-triangular L(v) = dP/dv in ONE vectorized pass over all mod_eq_terms
        zv_all = v[:, self.all_mod_idx]  # (B, M_tot, 3)
        fv_all, dfv_all = _pow_and_deriv(
            zv_all,
            self.all_mod_pw.unsqueeze(0),
            self.all_mod_pm1.unsqueeze(0),
            self.all_mod_pw_f.unsqueeze(0),
            self.all_mod_zero.unsqueeze(0),
        )
        c_all = self.all_mod_coeff.unsqueeze(0)  # (1, M_tot)
        f0, f1, f2 = fv_all[:, :, 0], fv_all[:, :, 1], fv_all[:, :, 2]
        dterms = [
            c_all * (f1 * f2) * dfv_all[:, :, 0],
            c_all * (f0 * f2) * dfv_all[:, :, 1],
            c_all * (f0 * f1) * dfv_all[:, :, 2],
        ]
        L_flat = torch.zeros((B, self.n_trees * self.n_trees), dtype=self.dtype, device=x.device)
        for k in range(3):
            act, flat_ij = self.L_scatter[k]
            if act.numel() > 0:
                L_flat.index_add_(1, flat_ij, dterms[k][:, act])
        L = L_flat.view(B, self.n_trees, self.n_trees)

        # Solve (I + L^T) Y = W_pep^T via exact block-backward substitution (q down to 2)
        Y = self.W_pep_T.unsqueeze(0).expand(B, -1, -1).clone()  # (B, n_trees, m_pep)
        for r in range(self.q, 1, -1):
            s_r, e_r = self.order_ranges[r]
            L_blk_T = L[:, s_r:e_r, :s_r].transpose(1, 2)  # (B, s_r, T_r)
            Y[:, :s_r, :] -= torch.bmm(L_blk_T, Y[:, s_r:e_r, :])

        # Assemble exact residual and Jacobian
        res_cl = u[:, self.cl_tree_idxs] - self.cl_targets.unsqueeze(0)
        res_pep = v @ self.W_pep_T
        res = torch.cat([res_cl, res_pep], dim=1)

        J_cl = du[:, self.cl_tree_idxs, :]  # (B, m_cl, nv)
        J_pep = torch.bmm(Y.transpose(1, 2), du)  # (B, m_pep, nv)
        J = torch.cat([J_cl, J_pep], dim=1)
        return res, J

    @torch.no_grad()
    def eval_stability_only(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Compute stability polynomial coefficients alpha (B, s+1) and
        imaginary-axis expansion d (B, s) where |R(iy)|^2 - 1 = sum_{m=1}^s d_m y^{2m}.
        """
        B = x.shape[0]
        A, b = self.unpack_batch(x)
        alphas = torch.empty((B, self.s + 1), dtype=self.dtype, device=x.device)
        alphas[:, 0] = 1.0
        vec = torch.ones((B, self.s), dtype=self.dtype, device=x.device)
        for k in range(1, self.s + 1):
            alphas[:, k] = (b * vec).sum(dim=-1)
            if k < self.s:
                vec = torch.bmm(A, vec.unsqueeze(-1)).squeeze(-1)

        M_stab = alphas[:, self.stab_k_idx] * self.stab_k_coeff.unsqueeze(0)  # (B, s, s+1)
        d = 0.5 * torch.bmm(M_stab, alphas.unsqueeze(-1)).squeeze(-1)
        return alphas, d

    @torch.no_grad()
    def eval_stability_and_jacobian(
        self, x: torch.Tensor
    ) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """
        Compute (alphas, d, dalphas, dd) with exact analytical Jacobians w.r.t. x.
        Shapes:
          alphas:  (B, s+1)
          d:       (B, s)
          dalphas: (B, s+1, n_vars)
          dd:      (B, s, n_vars)
        """
        B = x.shape[0]
        s = self.s
        nv = self.n_vars
        A, b = self.unpack_batch(x)

        alphas = torch.empty((B, s + 1), dtype=self.dtype, device=x.device)
        dalphas = torch.zeros((B, s + 1, nv), dtype=self.dtype, device=x.device)
        alphas[:, 0] = 1.0

        vec = torch.ones((B, s), dtype=self.dtype, device=x.device)
        dvec = torch.zeros((B, s, nv), dtype=self.dtype, device=x.device)

        for k in range(1, s + 1):
            alphas[:, k] = (b * vec).sum(dim=-1)
            da_k = torch.bmm(b.unsqueeze(1), dvec).squeeze(1)
            da_k[:, self.b_offset :] += vec
            dalphas[:, k, :] = da_k
            if k < s:
                next_vec = torch.bmm(A, vec.unsqueeze(-1)).squeeze(-1)
                next_dvec = torch.bmm(A, dvec)
                next_dvec[:, self.row_idx, self.var_idx] += vec[:, self.col_idx]
                vec = next_vec
                dvec = next_dvec

        M_stab = alphas[:, self.stab_k_idx] * self.stab_k_coeff.unsqueeze(0)  # (B, s, s+1)
        d = 0.5 * torch.bmm(M_stab, alphas.unsqueeze(-1)).squeeze(-1)
        dd = torch.bmm(M_stab, dalphas)
        return alphas, d, dalphas, dd


def compute_i_stab_from_alphas_np(alphas: np.ndarray, tol_lead: float = 1e-11) -> Tuple[float, float]:
    """
    Fast float64 polynomial-root computation of imaginary-axis stability I_stab and I_stab/s.
    Matches referee/oracle.py compute_exact_stability for converged methods.
    """
    s = len(alphas) - 1
    d = np.zeros(s + 1, dtype=np.float64)
    for m in range(1, s + 1):
        acc = 0.0
        for j in range(max(0, 2 * m - s), min(s, 2 * m) + 1):
            k = 2 * m - j
            sign = 1.0 if ((j - k) // 2) % 2 == 0 else -1.0
            acc += sign * alphas[j] * alphas[k]
        d[m] = acc

    m0 = None
    for m in range(1, s + 1):
        if abs(d[m]) > tol_lead:
            m0 = m
            break
    if m0 is None or d[m0] > 0.0:
        return 0.0, 0.0

    poly_desc = [d[m] for m in range(s, m0 - 1, -1)]
    while len(poly_desc) > 1 and abs(poly_desc[0]) < 1e-30:
        poly_desc.pop(0)
    if len(poly_desc) <= 1:
        return float("inf"), float("inf")

    roots = np.roots(poly_desc)
    pos_real = [
        float(r.real)
        for r in roots
        if abs(r.imag) < 1e-7 * max(1.0, abs(r.real)) and r.real > 1e-14
    ]
    if not pos_real:
        return 0.0, 0.0
    # Verify actual sign crossing of Q(x) = sum_{m=m0}^s d[m] x^{m-m0}
    pos_real.sort()
    i_stab = 0.0
    for x0 in pos_real:
        # Check just after x0
        eps = max(1e-8, 1e-6 * x0)
        q_after = sum(d[m] * ((x0 + eps) ** (m - m0)) for m in range(m0, s + 1))
        if q_after > 0.0:
            i_stab = math.sqrt(max(0.0, x0))
            break
    if i_stab == 0.0:
        i_stab = math.sqrt(max(0.0, pos_real[0]))
    return i_stab, i_stab / float(s)
