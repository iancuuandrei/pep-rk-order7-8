// Small dense kernels, templated on scalar type (double / V8 lanes / __float128).
#pragma once
#include "pep_eval.hpp"

namespace pep {

constexpr int tri(int i, int j) { return i * (i + 1) / 2 + j; }  // packed lower incl. diagonal
constexpr int tri_size(int n) { return n * (n + 1) / 2; }

// H += J^T J (packed lower), 8 rows per pass so that every H element is loaded/stored M/8 times only
template <class T, int M, int N> __attribute__((noinline)) void syrk(const T (*__restrict J)[N], T* __restrict H) {
    for (int k = 0; k < tri_size(N); k++) H[k] = bc<T>(0.0);
    int k = 0;
    for (; k + 8 <= M; k += 8)
        for (int i = 0; i < N; i++) {
            const T a0 = J[k][i], a1 = J[k + 1][i], a2 = J[k + 2][i], a3 = J[k + 3][i];
            const T a4 = J[k + 4][i], a5 = J[k + 5][i], a6 = J[k + 6][i], a7 = J[k + 7][i];
            T* __restrict h = H + tri(i, 0);
            for (int j = 0; j <= i; j++)
                h[j] = h[j] + a0 * J[k][j] + a1 * J[k + 1][j] + a2 * J[k + 2][j] + a3 * J[k + 3][j] + a4 * J[k + 4][j] +
                       a5 * J[k + 5][j] + a6 * J[k + 6][j] + a7 * J[k + 7][j];
        }
    for (; k < M; k++)
        for (int i = 0; i < N; i++) {
            const T a0 = J[k][i];
            T* __restrict h = H + tri(i, 0);
            for (int j = 0; j <= i; j++) h[j] += a0 * J[k][j];
        }
}

// (H + diag(dmp)) = L D L^T, packed. L has unit diagonal (diagonal slots hold 1/D). Bad pivots are clamped.
template <class T, int N> __attribute__((noinline)) void ldlt(const T* __restrict H, const T* __restrict dmp, T* __restrict L, T floor_) {
    T w[N];
    for (int i = 0; i < N; i++) {
        const T* __restrict hi = H + tri(i, 0);
        T* __restrict li = L + tri(i, 0);
        for (int j = 0; j < i; j++) {
            const T* __restrict lj = L + tri(j, 0);
            T s = hi[j];
            for (int k = 0; k < j; k++) s -= w[k] * lj[k];
            w[j] = s;
        }
        T dii = hi[i] + dmp[i];
        for (int k = 0; k < i; k++) {
            li[k] = w[k] * L[tri(k, k)];
            dii -= li[k] * w[k];
        }
        dii = dii > floor_ ? dii : floor_;
        li[i] = bc<T>(1.0) / dii;
    }
}
template <class T, int N> __attribute__((noinline)) void ldlt_solve(const T* __restrict L, const T* __restrict rhs, T* __restrict x) {
    for (int i = 0; i < N; i++) {
        const T* __restrict li = L + tri(i, 0);
        T s = rhs[i];
        for (int k = 0; k < i; k++) s -= li[k] * x[k];
        x[i] = s;
    }
    for (int i = 0; i < N; i++) x[i] = x[i] * L[tri(i, i)];
    for (int i = N - 1; i >= 0; i--) {
        const T* __restrict li = L + tri(i, 0);
        const T xi = x[i];
        for (int k = 0; k < i; k++) x[k] -= li[k] * xi;
    }
}

// Householder QR with column pivoting (scalar types); returns rank at relative tolerance tol.
// On exit R in upper triangle, reflectors below, tau[], perm[].
template <class T> int qrcp(T* A, int m, int n, T* tau, int* perm, T tol) {
    auto a = [&](int i, int j) -> T& { return A[size_t(i) * n + j]; };
    for (int j = 0; j < n; j++) perm[j] = j;
    const int kmax = m < n ? m : n;
    T r00 = 0;
    for (int k = 0; k < kmax; k++) {
        int best = k;
        T bn = -1;
        for (int j = k; j < n; j++) {
            T s = 0;
            for (int i = k; i < m; i++) s += a(i, j) * a(i, j);
            if (s > bn) bn = s, best = j;
        }
        if (best != k) {
            for (int i = 0; i < m; i++) std::swap(a(i, k), a(i, best));
            std::swap(perm[k], perm[best]);
        }
        T alpha = sqrtT(bn);
        if (k == 0) r00 = alpha;
        if (!(alpha > tol * r00) || alpha == 0) return k;
        if (a(k, k) > 0) alpha = -alpha;
        const T v0 = a(k, k) - alpha;
        tau[k] = -v0 / alpha;
        for (int i = k + 1; i < m; i++) a(i, k) /= v0;
        a(k, k) = alpha;
        for (int j = k + 1; j < n; j++) {
            T s = a(k, j);
            for (int i = k + 1; i < m; i++) s += a(i, k) * a(i, j);
            s *= tau[k];
            a(k, j) -= s;
            for (int i = k + 1; i < m; i++) a(i, j) -= s * a(i, k);
        }
    }
    return kmax;
}

// One-sided Jacobi SVD of an m x n matrix (row-major, m >= 1): singular values (desc) and right vectors V (n x n rows).
template <class T> void jacobi_svd(const T* Ain, int m, int n, T* sv, T* V, T* U = nullptr) {
    // work on columns: W = A^T stored row-wise (each row = one column of A)
    std::vector<T> W(size_t(n) * m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) W[size_t(j) * m + i] = Ain[size_t(i) * n + j];
    for (int i = 0; i < n * n; i++) V[i] = 0;
    for (int i = 0; i < n; i++) V[i * n + i] = 1;
    const T eps = std::is_same<T, Q128>::value ? T(1e-32) : T(1e-15);
    for (int sweep = 0; sweep < 40; sweep++) {
        bool any = false;
        for (int p = 0; p < n - 1; p++)
            for (int q = p + 1; q < n; q++) {
                T *wp = &W[size_t(p) * m], *wq = &W[size_t(q) * m];
                T a = 0, b = 0, c = 0;
                for (int i = 0; i < m; i++) a += wp[i] * wp[i], b += wq[i] * wq[i], c += wp[i] * wq[i];
                if (c * c <= eps * eps * a * b || (a == 0 && b == 0) || c == 0) continue;
                any = true;
                T zeta = (b - a) / (2 * c);
                T t = (zeta >= 0 ? T(1) : T(-1)) / ((zeta >= 0 ? zeta : -zeta) + sqrtT(1 + zeta * zeta));
                T cs = 1 / sqrtT(1 + t * t), sn = cs * t;
                for (int i = 0; i < m; i++) {
                    T x = wp[i], y = wq[i];
                    wp[i] = cs * x - sn * y;
                    wq[i] = sn * x + cs * y;
                }
                T *vp = V + p * n, *vq = V + q * n;
                for (int i = 0; i < n; i++) {
                    T x = vp[i], y = vq[i];
                    vp[i] = cs * x - sn * y;
                    vq[i] = sn * x + cs * y;
                }
            }
        if (!any) break;
    }
    std::vector<T> s2(n);
    std::vector<int> ord(n);
    for (int j = 0; j < n; j++) {
        T s = 0;
        for (int i = 0; i < m; i++) s += W[size_t(j) * m + i] * W[size_t(j) * m + i];
        s2[j] = sqrtT(s);
        ord[j] = j;
    }
    std::sort(ord.begin(), ord.end(), [&](int i, int j) { return s2[i] > s2[j]; });
    std::vector<T> V2(V, V + n * n);
    for (int k = 0; k < n; k++) {
        sv[k] = s2[ord[k]];
        for (int i = 0; i < n; i++) V[k * n + i] = V2[ord[k] * n + i];
        if (U)
            for (int i = 0; i < m; i++) U[k * m + i] = sv[k] > 0 ? W[size_t(ord[k]) * m + i] / sv[k] : T(0);
    }
}

}  // namespace pep
