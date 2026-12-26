"""Verify GPU float64 evaluator against arena/polisher.py (<1e-12) and benchmark RTX 5050 speed."""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import torch

ARENA_ROOT = Path(__file__).resolve().parent.parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import eval_residual_and_jacobian_f64, pack_tableau
from referee.oracle import compute_exact_stability, verify_lock
from referee.published_methods import PUBLISHED_METHODS
from solvers.cuda_pep.gpu_evaluator import GPUBSeriesEvaluator, compute_i_stab_from_alphas_np


def test_accuracy() -> None:
    assert verify_lock(), "Referee SHA-256 lock check failed!"
    rng = np.random.default_rng(42)

    configs = [
        (7, 3, 7),
        (8, 4, 7),
        (9, 4, 8),
        (10, 4, 8),
        (10, 5, 8),
        (11, 4, 8),
    ]
    print("=== 1. Exact Agreement Test vs arena/polisher.py (eval_residual_and_jacobian_f64) ===")
    for s, p, q in configs:
        ev = GPUBSeriesEvaluator(s, p, q, device="cuda")
        # Mix normal random, sparse with exact zeros, and negative values!
        xs = rng.normal(0.0, 0.4, size=(6, ev.n_vars))
        xs[1, ::3] = 0.0  # exact zeros test
        xs[2] = 0.0      # all-zero tableau test
        xs[3] = -np.abs(xs[3])  # all-negative test

        x_gpu = torch.tensor(xs, dtype=torch.float64, device="cuda")
        res_only = ev.eval_residual(x_gpu).cpu().numpy()
        res_gpu, J_gpu = ev.eval_residual_and_jacobian(x_gpu)
        res_gpu = res_gpu.cpu().numpy()
        J_gpu = J_gpu.cpu().numpy()

        max_res_err = 0.0
        max_J_err = 0.0
        max_only_err = float(np.max(np.abs(res_only - res_gpu)))
        for b in range(xs.shape[0]):
            r_ref, J_ref = eval_residual_and_jacobian_f64(xs[b], s, p, q)
            r_scale = max(1.0, float(np.max(np.abs(r_ref))))
            j_scale = max(1.0, float(np.max(np.abs(J_ref))))
            max_res_err = max(max_res_err, float(np.max(np.abs(res_gpu[b] - r_ref))) / r_scale)
            max_J_err = max(max_J_err, float(np.max(np.abs(J_gpu[b] - J_ref))) / j_scale)

        # Verify stability Jacobian via central finite differences
        alphas, d, dalphas, dd = ev.eval_stability_and_jacobian(x_gpu[:1])
        eps = 1e-7
        dd_fd = np.zeros_like(dd[0].cpu().numpy())
        for k in range(ev.n_vars):
            xp = x_gpu[:1].clone()
            xm = x_gpu[:1].clone()
            xp[0, k] += eps
            xm[0, k] -= eps
            _, dp = ev.eval_stability_only(xp)
            _, dm = ev.eval_stability_only(xm)
            dd_fd[:, k] = ((dp - dm) / (2.0 * eps))[0].cpu().numpy()
        dd_err = float(np.max(np.abs(dd[0].cpu().numpy() - dd_fd))) / max(1.0, float(np.max(np.abs(dd_fd))))

        assert not np.isnan(res_gpu).any() and not np.isnan(J_gpu).any()
        assert max_res_err < 1e-12, f"Residual mismatch {max_res_err}"
        assert max_J_err < 1e-12, f"Jacobian mismatch {max_J_err}"
        assert max_only_err < 1e-13, f"eval_residual vs eval_res_jac mismatch {max_only_err}"
        assert dd_err < 1e-7, f"Stability Jacobian FD mismatch {dd_err}"
        print(
            f"  PEP({s:2d},{p},{q}) [m={ev.m_eq:2d}, n={ev.n_vars:2d}]: "
            f"rel_res_err={max_res_err:.2e}, rel_J_err={max_J_err:.2e}, "
            f"res_only_diff={max_only_err:.2e}, stab_dJ_fd={dd_err:.2e}  [PASS]"
        )

    print("\n=== 2. Published Methods Cross-Check ===")
    for name in ["PEP(6,3,6)", "PEP(7,4,6)", "PEP(7,5,6)"]:
        m = PUBLISHED_METHODS[name]
        s, p, q = m["s"], m["p"], m["q"]
        A = [[float(v) for v in row] for row in m["A"]]
        b = [float(v) for v in m["b"]]
        x = np.array(pack_tableau(A, b), dtype=np.float64)[None, :]
        ev = GPUBSeriesEvaluator(s, p, q, device="cuda")
        x_gpu = torch.tensor(x, dtype=torch.float64, device="cuda")
        r_gpu = ev.eval_residual(x_gpu)[0].cpu().numpy()
        alphas, _ = ev.eval_stability_only(x_gpu)
        i_stab, i_per_s = compute_i_stab_from_alphas_np(alphas[0].cpu().numpy())
        ref_stab = compute_exact_stability([float(v) for v in alphas[0].cpu().numpy()])
        print(
            f"  {name}: max_res={np.max(np.abs(r_gpu)):.2e}, "
            f"I_stab/s GPU-helper={i_per_s:.4f} vs referee={ref_stab['I_stab_per_stage']:.4f}"
        )


def benchmark_speed() -> None:
    print("\n=== 3. RTX 5050 Batched Float64 Throughput Benchmark ===")
    for s, p, q, B in [(8, 4, 7, 1024), (8, 4, 7, 2048), (10, 4, 8, 512), (10, 4, 8, 1024), (11, 4, 8, 512)]:
        ev = GPUBSeriesEvaluator(s, p, q, device="cuda")
        x = torch.randn(B, ev.n_vars, dtype=torch.float64, device="cuda") * 0.25
        # Warmup
        _ = ev.eval_residual(x)
        _ = ev.eval_residual_and_jacobian(x)
        torch.cuda.synchronize()

        n_rep = 20
        t0 = time.perf_counter()
        for _ in range(n_rep):
            _ = ev.eval_residual(x)
        torch.cuda.synchronize()
        dt_r = (time.perf_counter() - t0) / n_rep

        t0 = time.perf_counter()
        for _ in range(n_rep):
            r, J = ev.eval_residual_and_jacobian(x)
            # Include LM normal equations + Cholesky solve!
            JT = J.transpose(1, 2)
            H = torch.bmm(JT, J)
            g = torch.bmm(JT, r.unsqueeze(-1))
            H.diagonal(dim1=1, dim2=2).add_(1e-3)
            L, _ = torch.linalg.cholesky_ex(H)
            _ = torch.cholesky_solve(-g, L)
        torch.cuda.synchronize()
        dt_lm = (time.perf_counter() - t0) / n_rep

        mem_mb = torch.cuda.max_memory_allocated() / (1024 * 1024)
        torch.cuda.reset_peak_memory_stats()
        print(
            f"  PEP({s:2d},{p},{q}) B={B:4d}: "
            f"res_only={dt_r*1000:6.2f} ms ({B/dt_r/1e3:6.1f}k traj/s) | "
            f"full_LM_step={dt_lm*1000:6.2f} ms ({B/dt_lm/1e3:5.1f}k traj/s) | "
            f"peak_VRAM={mem_mb:6.0f} MB"
        )


if __name__ == "__main__":
    test_accuracy()
    benchmark_speed()
