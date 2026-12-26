// minimal.cpp -- PEP methods of the class C(2)+D(1) in DEFECT COORDINATES (THEORY_REPORT, "Generation 2").
//
// Stages:  1 (c=0) | kernel stages 2..kap | active stages x_1..x_n | last stage c=1      s = kap+n+1
//   kap=2 : b2=0, C(2) fails only at stage 2, a_i2 arbitrary
//   kap=3 : b2=b3=0, a_i2=0 (i>=4); C(2) holds at stage 3, stage 3 is invisible to b
// Everything that can be eliminated in closed form is eliminated:
//   b            interpolatory (plus null-vector parameters if there are more nodes than conditions)
//   last nodes   from the quadrature conditions beyond interpolation (at most one)
//   alpha_i      = a_{i,kap} c_kap = X(x_i) / (b_i (1-x_i) w'(x_i)), deg X <= n-1-(q-7+kk), scale from row 1
//   a_{i,1}      from C(2),  a_{i,first} from the row sum,  last row from D(1)
//   c_2          is a gauge parameter and does not occur at all
// Unknowns: nodes, X coefficients, g=c_3 (kap=3), a_ij (2<=j<i<=n).
// Residuals: the PEP equations in defect form + the kernel-stage conditions that are not built in.
//
//   C_m = A c^m - c^{m+1}/(m+1)  (de,rh,si,ch = C_2..C_5),   D_k = A^T(b c^k) - b(1-c^{k+1})/(k+1)  (ep,ze,et,om)
//   N_{k,m} = b.(c^k C_m)
//   6a 2N13=3N22   7a 2N14=4N32   8a 2N15=5N42   8b 3N24=4N33
//   6b ep.de=0     7b 2ep.rh+3ze.de=0   8c 2ep.si+4et.de=0   8e ze.rh=0
//   7c b.de^2=4ep.(c de)   8d b.(de rh)=2ep.(c rh)+3ze.(c de)   8g b.(c de^2)=2ep.(c^2 de)
//   8f 2ep.A rh=3ze.A de   8h b.(de A de)=2ep.(c A de)-2ep.A(c de)   8i ep.A^2 de=0
//
//   g++ -O3 -march=native -std=gnu++17 -fopenmp "-Wa,-muse-unaligned-vector-move" -o minimal.exe minimal.cpp
//   minimal --kap 3 --s 8 --q 7 --p 4 --tmax 10 --out logs/min_847.jsonl
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using C = std::complex<double>;
static const int NM = 12;  // max active stages + 2

struct Cfg {
    int kap = 3, n = 4, q = 7, p = 4;
    int th = 0;  // 1: deformed C(3) eliminated,  A c^2 = P2(c), P2 = x^3/3 + theta x(x-1)(2x-1)  (kap=3)
    int y = 0;   // 1: pi-regularisation  y.phi(tau)=pi(tau), |tau|<=5   (q=8: V_5 always has relations)
    int s() const { return kap + n + 1; }
    int extra() const { return q - (n + 2); }
    int nnode() const { return n - std::max(0, extra()); }
    int nnull() const { return std::max(0, -extra()); }
    int xcond() const { return kap == 2 ? q - 4 : q - 5; }  // number of vanishing moments of X
    int nX() const { return n - xcond() - 1; }              // free X coefficients after scaling
    //         2: additionally A c^3 = P3(c) + lambda a_3  (deformed C(4) modulo the kernel column), q=8, kap=3
    int nrow() const { return th == 2 ? (n - 3) * (n - 4) / 2 : th ? (n - 2) * (n - 3) / 2 : (n - 1) * (n - 2) / 2; }
    int nXu() const { return std::max(0, nX() - th); }  // th: alpha_2 (and alpha_3) are prescribed by rows 2 (and 3)
    int ny() const { return y ? std::max(0, n + 2 - 5) : 0; }
    int nx() const { return nnode() + nnull() + nXu() + (kap == 3 ? 1 : 0) + (th == 2) + nrow() + ny(); }
};

template <class T>
struct St {
    int n;
    T x[NM], b[NM], al[NM], a[NM][NM], g, b0;  // indices 1..n active, n+1 last
    T y[NM];                                   // y[0] = first stage
    T r2, r3;                                  // consistency residuals of rows 2 and 3 (theta-mode 2)
};

template <class T>
static void solve3(T A[3][4], T* x) {  // Cramer (small, smooth, works for complex-step)
    auto det = [&](int a, int b, int c) {
        return A[0][a] * (A[1][b] * A[2][c] - A[1][c] * A[2][b]) - A[0][b] * (A[1][a] * A[2][c] - A[1][c] * A[2][a]) + A[0][c] * (A[1][a] * A[2][b] - A[1][b] * A[2][a]);
    };
    T d = 1.0 / det(0, 1, 2);
    x[0] = det(3, 1, 2) * d;
    x[1] = det(0, 3, 2) * d;
    x[2] = det(0, 1, 3) * d;
}

// theta-mode 2:  Ac = c^2/2, Ac^2 = P2(c), Ac^3 + (G3-g^2) alpha = P3(c)  on all active rows, alpha_i = a_{i,3} g
template <class T>
static bool build4(const Cfg& K, const T* v, int q, const T* w, T* m, St<T>& M) {
    const int n = K.n, nX = K.nX();
    T* x = M.x;
    const T nu = v[q++];
    M.al[1] = x[1] * x[1] * 0.5;
    const T th = (M.al[1] * M.g - x[1] * x[1] * x[1] * (1.0 / 3)) / (x[1] * (x[1] - 1.0) * (2.0 * x[1] - 1.0));
    auto P2 = [&](const T& z) { return z * z * z * (1.0 / 3) + th * z * (z - 1.0) * (2.0 * z - 1.0); };
    auto P3 = [&](const T& z) { return z * z * z * z * 0.25 + z * (z - 1.0) * (1.5 * th * (2.0 * z - 1.0) + nu * (5.0 * z * z - 5.0 * z + 1.0)); };
    const T G3 = P3(x[1]) / M.al[1];
    for (int i = 0; i < NM; ++i)
        for (int k = 0; k < NM; ++k) M.a[i][k] = T(0);
    M.al[2] = (P2(x[2]) - x[2] * x[2] * 0.5 * x[1]) / (M.g - x[1]);
    M.a[2][1] = (x[2] * x[2] * 0.5 - M.al[2]) / x[1];
    M.r2 = M.al[2] * G3 + M.a[2][1] * x[1] * x[1] * x[1] - P3(x[2]);
    {
        T S[3][4] = {{T(1), x[1], x[2], x[3] * x[3] * 0.5}, {M.g, x[1] * x[1], x[2] * x[2], P2(x[3])}, {G3, x[1] * x[1] * x[1], x[2] * x[2] * x[2], P3(x[3])}}, z[3];
        solve3(S, z);
        M.al[3] = z[0], M.a[3][1] = z[1], M.a[3][2] = z[2];
    }
    const T t = M.al[1] * M.b[1] * (1.0 - x[1]) * w[1];
    auto rel = [&](int i) { return M.al[i] * M.b[i] * (1.0 - x[i]) * w[i] / t - 1.0; };
    const T d2 = x[2] - x[1], d3 = x[3] - x[1];
    T R2 = rel(2), R3 = rel(3), p2 = d2 * d2, p3 = d3 * d3;
    for (int k = 2; k < nX; ++k) p2 *= d2, p3 *= d3, R2 -= m[k] * p2, R3 -= m[k] * p3;
    if (nX >= 2) {  // m0 d + m1 d^2 = R
        const T dt = d2 * d3 * (d3 - d2);
        m[0] = (R2 * d3 * d3 - R3 * d2 * d2) / dt;
        m[1] = (d2 * R3 - d3 * R2) / dt;
    } else {
        m[0] = R2 / d2;
        M.r3 = R3 - m[0] * d3;
    }
    for (int i = 4; i <= n; ++i) {
        T X(1), pw(1);
        for (int k = 0; k < nX; ++k) pw *= x[i] - x[1], X += m[k] * pw;
        M.al[i] = t * X / (M.b[i] * (1.0 - x[i]) * w[i]);
        T r1 = x[i] * x[i] * 0.5 - M.al[i], r2 = P2(x[i]) - M.al[i] * M.g, r3 = P3(x[i]) - M.al[i] * G3;
        for (int j = 4; j < i; ++j) {
            const T a = v[q++], y = x[j];
            M.a[i][j] = a;
            r1 -= a * y, r2 -= a * y * y, r3 -= a * y * y * y;
        }
        T S[3][4] = {{x[1], x[2], x[3], r1}, {x[1] * x[1], x[2] * x[2], x[3] * x[3], r2}, {x[1] * x[1] * x[1], x[2] * x[2] * x[2], x[3] * x[3] * x[3], r3}}, z[3];
        solve3(S, z);
        for (int k = 0; k < 3; ++k) M.a[i][k + 1] = z[k];
    }
    const int L = n + 1;
    for (int j = 1; j <= n; ++j) {
        T r = M.b[j] * (1.0 - x[j]);
        for (int i = j + 1; i <= n; ++i) r -= M.b[i] * M.a[i][j];
        M.a[L][j] = r / M.b[L];
    }
    T r(0);
    for (int i = 1; i <= n; ++i) r -= M.b[i] * M.al[i];
    M.al[L] = r / M.b[L];
    return true;
}

template <class T>
static bool build(const Cfg& K, const T* v, St<T>& M) {
    const int n = K.n;
    M.n = n;
    if (K.extra() > 1 || K.nX() < 0) return false;
    int q = 0;
    for (int i = 1; i <= K.nnode(); ++i) M.x[i] = v[q++];
    if (K.extra() == 1) {
        T P[NM + 2], N[NM + 2];
        int d = 0;
        P[0] = T(1);
        for (int i = 1; i < n; ++i) {
            for (int m = 0; m <= d + 1; ++m) N[m] = T(0);
            for (int m = 0; m <= d; ++m) N[m + 1] += P[m], N[m] -= M.x[i] * P[m];
            ++d;
            for (int m = 0; m <= d; ++m) P[m] = N[m];
        }
        T M0(0), M1(0);
        for (int m = 0; m <= d; ++m) M0 -= P[m] * (1.0 / ((m + 2.0) * (m + 3.0))), M1 -= P[m] * (1.0 / ((m + 3.0) * (m + 4.0)));
        M.x[n] = M1 / M0;
    }
    M.x[0] = T(0);
    M.x[n + 1] = T(1);
    // interpolatory weights on 0,x_1..x_n,1
    for (int i = 0; i <= n + 1; ++i) {
        T P[NM + 2], N[NM + 2], den(1);
        int d = 0;
        P[0] = T(1);
        for (int k = 0; k <= n + 1; ++k) {
            if (k == i) continue;
            for (int m = 0; m <= d + 1; ++m) N[m] = T(0);
            for (int m = 0; m <= d; ++m) N[m + 1] += P[m], N[m] -= M.x[k] * P[m];
            ++d;
            for (int m = 0; m <= d; ++m) P[m] = N[m];
            den *= M.x[i] - M.x[k];
        }
        T I(0);
        for (int m = 0; m <= d; ++m) I += P[m] * (1.0 / (m + 1.0));
        M.b[i] = I / den;
        if (K.nnull()) {  // null vectors c^k/W'(c)
            T pw(1);
            for (int k = 0; k < K.nnull(); ++k) {
                M.b[i] += v[q + k] * pw / den;
                pw *= M.x[i];
            }
        }
    }
    q += K.nnull();
    M.b0 = M.b[0];
    T w[NM];
    for (int i = 1; i <= n; ++i) {
        w[i] = T(1);
        for (int k = 1; k <= n; ++k)
            if (k != i) w[i] *= M.x[i] - M.x[k];
    }
    // X(z) = t (1 + m1 (z-x1) + m2 (z-x1)^2 ..),  X(x1) = t  fixed by alpha_1 = x1^2/2
    T m[NM];
    const int nX = K.nX(), nXu = K.nXu();
    for (int k = 0; k < nXu; ++k) m[k + K.th] = v[q++];
    M.g = K.kap == 3 ? v[q++] : T(0);
    M.r2 = M.r3 = T(0);
    if (K.th == 2) return build4(K, v, q, w, m, M);
    M.al[1] = M.x[1] * M.x[1] * 0.5;
    T t = M.al[1] * M.b[1] * (1.0 - M.x[1]) * w[1], th(0);
    auto P2 = [&](const T& z) { return z * z * z * (1.0 / 3) + th * z * (z - 1.0) * (2.0 * z - 1.0); };
    if (K.th) {
        // row 1: alpha_1 g = P2(x1) gives theta;  row 2: a21 x1 + al2 = x2^2/2, a21 x1^2 + al2 g = P2(x2)
        th = (M.al[1] * M.g - M.x[1] * M.x[1] * M.x[1] * (1.0 / 3)) / (M.x[1] * (M.x[1] - 1.0) * (2.0 * M.x[1] - 1.0));
        M.al[2] = (P2(M.x[2]) - M.x[2] * M.x[2] * 0.5 * M.x[1]) / (M.g - M.x[1]);
        const T dz = M.x[2] - M.x[1];
        T X2 = M.al[2] * M.b[2] * (1.0 - M.x[2]) * w[2] / t - 1.0, pw = dz;
        for (int k = 1; k < nX; ++k) pw *= dz, X2 -= m[k] * pw;
        m[0] = X2 / dz;
    }
    for (int i = K.th ? 3 : 2; i <= n; ++i) {
        T X(1), pw(1);
        for (int k = 0; k < nX; ++k) pw *= M.x[i] - M.x[1], X += m[k] * pw;
        M.al[i] = t * X / (M.b[i] * (1.0 - M.x[i]) * w[i]);
    }
    for (int i = 0; i < NM; ++i)
        for (int k = 0; k < NM; ++k) M.a[i][k] = T(0);
    if (!K.th) {
        for (int i = 2; i <= n; ++i) {
            T r = M.x[i] * M.x[i] * 0.5 - M.al[i];
            for (int j = 2; j < i; ++j) M.a[i][j] = v[q++], r -= M.a[i][j] * M.x[j];
            M.a[i][1] = r / M.x[1];
        }
    } else {
        M.a[2][1] = (M.x[2] * M.x[2] * 0.5 - M.al[2]) / M.x[1];
        for (int i = 3; i <= n; ++i) {
            T r1 = M.x[i] * M.x[i] * 0.5 - M.al[i], r2 = P2(M.x[i]) - M.al[i] * M.g;
            for (int j = 3; j < i; ++j) M.a[i][j] = v[q++], r1 -= M.a[i][j] * M.x[j], r2 -= M.a[i][j] * M.x[j] * M.x[j];
            const T d = M.x[2] - M.x[1];
            M.a[i][1] = (r1 * M.x[2] - r2) / (M.x[1] * d);
            M.a[i][2] = (r2 - r1 * M.x[1]) / (M.x[2] * d);
        }
    }
    if (K.y) {  // y.c^k = 1 (k=0..4):  y = e_last + sum_k z_k c^k/W'(c)
        for (int i = 0; i <= n + 1; ++i) {
            T den(1), s(0), pw(1);
            for (int k = 0; k <= n + 1; ++k)
                if (k != i) den *= M.x[i] - M.x[k];
            for (int k = 0; k < K.ny(); ++k) s += v[q + k] * pw, pw *= M.x[i];
            M.y[i] = s / den + (i == n + 1 ? 1.0 : 0.0);
        }
        q += K.ny();
    }
    const int L = n + 1;
    for (int j = 1; j <= n; ++j) {
        T r = M.b[j] * (1.0 - M.x[j]);
        for (int i = j + 1; i <= n; ++i) r -= M.b[i] * M.a[i][j];
        M.a[L][j] = r / M.b[L];
    }
    T r(0);
    for (int i = 1; i <= n; ++i) r -= M.b[i] * M.al[i];
    M.al[L] = r / M.b[L];
    return true;
}

// order of residuals: first the ones linear in the rows (returned count nl), then the nonlinear ones
template <class T>
static int residual(const Cfg& K, const T* v, T* F, St<T>& M, int* nlin = nullptr) {
    if (!build(K, v, M)) return -1;
    const int n = K.n, L = n + 1;
    auto& a = M.a;
    T *x = M.x, *b = M.b, *al = M.al;
    T pw[9][NM];
    for (int i = 1; i <= L; ++i) {
        pw[0][i] = T(1);
        for (int k = 1; k < 9; ++k) pw[k][i] = pw[k - 1][i] * x[i];
    }
    const int mC = K.q == 8 ? 5 : 4;
    T Cd[6][NM], Dd[5][NM];
    for (int m = 2; m <= mC; ++m) {
        T gp = M.g;
        for (int k = 2; k < m; ++k) gp *= M.g;  // g^{m-1}
        for (int i = 1; i <= L; ++i) {
            T r = al[i] * gp - pw[m + 1][i] * (1.0 / (m + 1));
            for (int j = 1; j < i; ++j) r += a[i][j] * pw[m][j];
            Cd[m][i] = r;
        }
    }
    const int mD = K.q == 8 ? 4 : 3;
    for (int k = 1; k <= mD; ++k)
        for (int j = 1; j <= n; ++j) {
            T r = b[j] * (pw[k + 1][j] - 1.0) * (1.0 / (k + 1));
            for (int i = j + 1; i <= L; ++i) r += b[i] * pw[k][i] * a[i][j];
            Dd[k][j] = r;
        }
    auto Nk = [&](int k, int m) {
        T r(0);
        for (int i = 1; i <= L; ++i) r += b[i] * pw[k][i] * Cd[m][i];
        return r;
    };
    T *de = Cd[2], *rh = Cd[3], *si = Cd[4], *ep = Dd[1], *ze = Dd[2], *et = Dd[3];
    auto dot = [&](const T* u, const T* w) {
        T r(0);
        for (int i = 1; i <= n; ++i) r += u[i] * w[i];
        return r;
    };
    int f = 0;
    const double w6 = 40, w7 = 80, w8 = 160;
    // ---- linear in the rows
    if (K.th == 2) {
        F[f++] = M.r2 * w6;
        if (K.nX() < 2) F[f++] = M.r3;
    }
    F[f++] = dot(ep, al) * w6;                  // K1 (A^T eps)_kap
    F[f++] = (2.0 * Nk(1, 3) - 3.0 * Nk(2, 2)) * w6;  // 6a
    F[f++] = (2.0 * Nk(1, 4) - 4.0 * Nk(3, 2)) * w7;  // 7a
    const bool k2 = K.kap == 2 || K.q == 8;
    if (k2) {
        F[f++] = dot(ze, al) * w7;  // K2 (A^T zeta)_kap
        T r(0);
        for (int i = 1; i <= L; ++i) r += b[i] * de[i] * al[i];
        for (int i = 1; i <= n; ++i) r -= 2.0 * x[i] * ep[i] * al[i];
        F[f++] = r * w7;  // K4 (A^T(b de - 2 c ep))_kap
    }
    if (K.q == 8) {
        F[f++] = (2.0 * Nk(1, 5) - 5.0 * Nk(4, 2)) * w8;  // 8a
        F[f++] = (3.0 * Nk(2, 4) - 4.0 * Nk(3, 3)) * w8;  // 8b
    }
    if (K.p >= 5) F[f++] = Nk(1, 2) * w6;
    if (K.p >= 6) F[f++] = Nk(1, 3) * w6;
    if (K.p >= 7) F[f++] = Nk(2, 3) * w7, F[f++] = Nk(1, 4) * w7;
    if (nlin) *nlin = f;
    // ---- nonlinear
    F[f++] = dot(ep, de) * w6;                                  // 6b
    F[f++] = (2.0 * dot(ep, rh) + 3.0 * dot(ze, de)) * w7;      // 7b
    {
        T r(0);
        for (int i = 1; i <= L; ++i) r += b[i] * de[i] * de[i];
        for (int i = 1; i <= n; ++i) r -= 4.0 * ep[i] * x[i] * de[i];
        F[f++] = r * w7;  // 7c
    }
    if (K.p >= 7) {  // classical order 7 also needs ep.rh = 0 (hence ze.de = 0) and b.de^2 = 0
        F[f++] = dot(ep, rh) * w7;
        T r(0);
        for (int i = 1; i <= L; ++i) r += b[i] * de[i] * de[i];
        F[f++] = r * w7;
    }
    T Ate[NM];
    if (k2) {
        T r(0);
        for (int j = 1; j <= n; ++j) {
            Ate[j] = T(0);
            for (int i = j + 1; i <= n; ++i) Ate[j] += ep[i] * a[i][j];
            r += Ate[j] * al[j];
        }
        F[f++] = r * w7;  // K3 (A^T A^T eps)_kap
    }
    if (K.kap == 2) {
        T r(0);
        for (int i = 1; i <= L; ++i) r += b[i] * al[i] * al[i];
        F[f++] = r * w6;  // S
    }
    if (K.q == 8) {
        T Ad[NM], Ar[NM], Acd[NM];
        for (int i = 1; i <= L; ++i) {
            Ad[i] = Ar[i] = Acd[i] = T(0);
            for (int j = 1; j < i; ++j) Ad[i] += a[i][j] * de[j], Ar[i] += a[i][j] * rh[j], Acd[i] += a[i][j] * x[j] * de[j];
        }
        F[f++] = (2.0 * dot(ep, si) + 4.0 * dot(et, de)) * w8;  // 8c
        F[f++] = dot(ze, rh) * w8;                              // 8e
        F[f++] = (2.0 * dot(ep, Ar) - 3.0 * dot(ze, Ad)) * w8;  // 8f
        F[f++] = dot(Ate, Ad) * w8;                             // 8i
        T rd(0), rg(0), rhh(0);
        for (int i = 1; i <= L; ++i) rd += b[i] * de[i] * rh[i], rg += b[i] * x[i] * de[i] * de[i], rhh += b[i] * de[i] * Ad[i];
        for (int i = 1; i <= n; ++i) {
            rd -= 2.0 * ep[i] * x[i] * rh[i] + 3.0 * ze[i] * x[i] * de[i];
            rg -= 2.0 * ep[i] * x[i] * x[i] * de[i];
            rhh -= 2.0 * ep[i] * x[i] * Ad[i] - 2.0 * ep[i] * Acd[i];
        }
        F[f++] = rd * w8;   // 8d
        F[f++] = rg * w8;   // 8g
        F[f++] = rhh * w8;  // 8h
        T Aal[NM];
        if (K.kap == 2) {  // kernel stage 2 at q=8: (w_tau)_2 = 0 for |tau| = 7 as well (9 further conditions)
            for (int i = 1; i <= L; ++i) {
                Aal[i] = T(0);
                for (int j = 1; j < i; ++j) Aal[i] += a[i][j] * al[j];
            }
            T k5(0), s2(0), k6(0), k7(0), k8(0), k10(0), k12(0);
            for (int i = 1; i <= L; ++i) {
                k5 += b[i] * x[i] * de[i] * al[i];
                s2 += b[i] * x[i] * al[i] * al[i];
                k6 += b[i] * rh[i] * al[i];
                k7 += b[i] * Ad[i] * al[i];
                k8 += b[i] * al[i] * Aal[i];
                k10 += b[i] * de[i] * Aal[i];
            }
            for (int i = 1; i <= n; ++i) {
                k5 -= x[i] * x[i] * ep[i] * al[i];
                k6 -= 3.0 * x[i] * ze[i] * al[i];
                k7 += 2.0 * x[i] * Ate[i] * al[i];
                k10 -= 2.0 * x[i] * ep[i] * Aal[i];
                k12 += Ate[i] * Aal[i];
            }
            F[f++] = k5 * w8, F[f++] = s2 * w8, F[f++] = k6 * w8, F[f++] = k7 * w8, F[f++] = k8 * w8;
            F[f++] = dot(et, al) * w8, F[f++] = k10 * w8, F[f++] = dot(ze, Aal) * w8, F[f++] = k12 * w8;
        }
        if (K.y) {
            if (K.kap == 2) {  // column 2 has order 4, so c a_2 and A a_2 have order 5
                T u1(0), u2(0);
                for (int i = 1; i <= L; ++i) u1 += M.y[i] * x[i] * al[i], u2 += M.y[i] * Aal[i];
                F[f++] = u1, F[f++] = u2;
            }
            // y3: A^2 e_2 ~ column kap is itself an order-5 elementary weight, so y.alpha = 0 belongs to the list
            T y1(0), y2(0), y3(0), y4(0), y5(0);
            for (int i = 1; i <= L; ++i) y1 += M.y[i] * de[i], y2 += M.y[i] * x[i] * de[i], y3 += M.y[i] * rh[i], y4 += M.y[i] * Ad[i], y5 += M.y[i] * al[i];
            F[f++] = y5;
            F[f++] = y3;
            if (!K.th) {  // automatically satisfied when A c^2 = P2(c)
                F[f++] = y1;
                F[f++] = y2;
                F[f++] = y4;
            }
        }
    }
    return f;
}

static bool lsq(const std::vector<double>& J, const std::vector<double>& r, int m, int n, double mu, std::vector<double>& d) {
    static thread_local std::vector<double> S, y, v;
    const int M = m + n;
    S.assign((size_t)M * n, 0.0);
    y.assign(M, 0.0);
    for (int i = 0; i < m; ++i) {
        for (int k = 0; k < n; ++k) S[i * n + k] = J[i * n + k];
        y[i] = -r[i];
    }
    for (int k = 0; k < n; ++k) {
        double cn = 0;
        for (int i = 0; i < m; ++i) cn += J[i * n + k] * J[i * n + k];
        S[(m + k) * n + k] = std::sqrt(mu * std::max(cn, 1e-8));
    }
    v.resize(M);
    for (int k = 0; k < n; ++k) {
        double nr = 0;
        for (int i = k; i < M; ++i) nr += S[i * n + k] * S[i * n + k];
        nr = std::sqrt(nr);
        if (!(nr > 0) || !std::isfinite(nr)) return false;
        double al = S[k * n + k] > 0 ? -nr : nr, vv = 0;
        for (int i = k; i < M; ++i) v[i] = S[i * n + k];
        v[k] -= al;
        for (int i = k; i < M; ++i) vv += v[i] * v[i];
        if (vv == 0) continue;
        for (int c = k; c < n; ++c) {
            double dt = 0;
            for (int i = k; i < M; ++i) dt += v[i] * S[i * n + c];
            dt *= 2 / vv;
            for (int i = k; i < M; ++i) S[i * n + c] -= dt * v[i];
        }
        double dt = 0;
        for (int i = k; i < M; ++i) dt += v[i] * y[i];
        dt *= 2 / vv;
        for (int i = k; i < M; ++i) y[i] -= dt * v[i];
    }
    d.resize(n);
    for (int k = n - 1; k >= 0; --k) {
        double t = y[k];
        for (int c = k + 1; c < n; ++c) t -= S[k * n + c] * d[c];
        d[k] = t / S[k * n + k];
        if (!std::isfinite(d[k])) return false;
    }
    return true;
}

static void init_rows(const Cfg& K, std::vector<double>& x) {
    const int n = K.nx(), nf = K.nrow(), q0 = n - nf - K.ny();
    if (!nf) return;
    St<double> M;
    double F0[64], F1[64];
    int nl = 0;
    if (residual(K, x.data(), F0, M, &nl) < 0) return;
    std::vector<double> J(nl * nf), r(nl), d, y;
    for (int k = 0; k < nf; ++k) {
        y = x;
        y[q0 + k] += 1.0;
        residual(K, y.data(), F1, M);
        for (int i = 0; i < nl; ++i) J[i * nf + k] = F1[i] - F0[i];
    }
    for (int i = 0; i < nl; ++i) {
        double s = 0;
        for (int k = 0; k < nf; ++k) s += J[i * nf + k] * J[i * nf + k];
        s = std::sqrt(s);
        s = s > 1e-10 ? 1 / s : 0;  // equations that do not contain the free rows are skipped here
        for (int k = 0; k < nf; ++k) J[i * nf + k] *= s;
        r[i] = F0[i] * s;
    }
    if (lsq(J, r, nl, nf, 1e-6, d))
        for (int k = 0; k < nf; ++k) x[q0 + k] += d[k];
}

static std::string arg(int argc, char** argv, const char* k, const char* d) {
    for (int i = 1; i + 1 < argc; ++i)
        if (!std::strcmp(argv[i], k)) return argv[i + 1];
    return d;
}

int main(int argc, char** argv) {
    Cfg K;
    K.kap = atoi(arg(argc, argv, "--kap", "3").c_str());
    int s = atoi(arg(argc, argv, "--s", "8").c_str());
    K.n = s - K.kap - 1;
    K.q = atoi(arg(argc, argv, "--q", "7").c_str());
    K.p = atoi(arg(argc, argv, "--p", "4").c_str());
    K.th = atoi(arg(argc, argv, "--theta", "0").c_str());
    K.y = K.q == 8 && K.th < 2 ? atoi(arg(argc, argv, "--y", "1").c_str()) : 0;
    const double tmax = atof(arg(argc, argv, "--tmax", "10").c_str());
    const int threads = atoi(arg(argc, argv, "--threads", "12").c_str());
    const long seed = atol(arg(argc, argv, "--seed", "1").c_str());
    const long maxsol = atol(arg(argc, argv, "--maxsol", "1000000").c_str());
    const int maxit = atoi(arg(argc, argv, "--maxit", "250").c_str());
    const double amax = atof(arg(argc, argv, "--amax", "1000").c_str());
    const double lo = atof(arg(argc, argv, "--lo", "0").c_str()), hi = atof(arg(argc, argv, "--hi", "1").c_str());
    const double keep = atof(arg(argc, argv, "--keepmax", "30").c_str());
    const int show = atoi(arg(argc, argv, "--show", "3").c_str());
    const int dump = atoi(arg(argc, argv, "--dump", "0").c_str());
    const double rtol = atof(arg(argc, argv, "--rtol", "1e-7").c_str());
    const double bmax = atof(arg(argc, argv, "--bmax", "0").c_str());
    std::string out = arg(argc, argv, "--out", "");
    FILE* fo = out.empty() ? nullptr : fopen(out.c_str(), "a");
    const int n = K.nx();
    double Ft[64];
    St<double> Mt;
    std::vector<double> xt(n, 0.37);
    for (int i = 0; i < n; ++i) xt[i] = 0.1 + 0.77 * std::fmod(0.61803 * (i + 1), 1.0);
    const int m = residual(K, xt.data(), Ft, Mt);
    printf("defect coordinates: PEP(%d,%d,%d) kap=%d active=%d  unknowns %d (nodes %d, null %d, X %d, rows %d)  residuals %d  theta-mode %d  y %d\n", s, K.p, K.q, K.kap, K.n, n, K.nnode(), K.nnull(), K.nXu(), K.nrow(), m, K.th, K.ny());
    if (m < 0) return 1;
    // --from file.jsonl : read full tableaux, convert to defect coordinates, print |F| and the singular values
    std::string from = arg(argc, argv, "--from", "");
    if (!from.empty()) {
        std::ifstream fi(from);
        std::string l;
        int cnt = 0;
        while (std::getline(fi, l) && cnt < show) {
            auto p0 = l.find("\"x\":[");
            if (p0 == std::string::npos) continue;
            std::vector<double> z;
            std::string t = l.substr(p0 + 5);
            for (char& ch : t)
                if (ch == ',' || ch == '"' || ch == ']') ch = ' ';
            std::stringstream ss(t);
            double d;
            while (ss >> d) z.push_back(d);
            const int nA = s * (s - 1) / 2;
            if ((int)z.size() < nA + s) continue;
            auto A = [&](int i, int j) { return z[(i - 1) * (i - 2) / 2 + j - 1]; };
            auto cc = [&](int i) {
                double r = 0;
                for (int j = 1; j < i; ++j) r += A(i, j);
                return r;
            };
            std::vector<double> x(n, 0.0);
            int q = 0;
            std::vector<double> nd(K.n + 2);
            for (int i = 1; i <= K.n; ++i) nd[i] = cc(K.kap + i);
            for (int i = 1; i <= K.nnode(); ++i) x[q++] = nd[i];
            q += K.nnull();
            const double g = cc(K.kap);
            std::vector<double> X(K.n + 1);
            for (int i = 1; i <= K.n; ++i) {
                double w = 1;
                for (int k = 1; k <= K.n; ++k)
                    if (k != i) w *= nd[i] - nd[k];
                X[i] = A(K.kap + i, K.kap) * g * z[nA + K.kap + i - 1] * (1 - nd[i]) * w;
            }
            // Newton coefficients -> powers of (z-x1): solve small Vandermonde
            const int nX = K.nX();
            std::vector<double> J2(nX * nX), r2(nX), sol;
            for (int i = 0; i < nX; ++i) {
                double pw = 1;
                for (int k = 0; k < nX; ++k) pw *= nd[i + 2] - nd[1], J2[i * nX + k] = pw;
                r2[i] = -(X[i + 2] / X[1] - 1);
            }
            if (nX) lsq(J2, r2, nX, nX, 1e-300, sol);
            for (int k = K.th ? 1 : 0; k < nX; ++k) x[q++] = sol[k];
            if (K.kap == 3) x[q++] = g;
            for (int i = K.th ? 3 : 2; i <= K.n; ++i)
                for (int j = K.th ? 3 : 2; j < i; ++j) x[q++] = A(K.kap + i, K.kap + j);
            double F[64];
            St<double> M;
            residual(K, x.data(), F, M);
            double ss2 = 0;
            for (int i = 0; i < m; ++i) ss2 += F[i] * F[i];
            printf("  %s line %d: |F|=%.2e\n   F:", from.c_str(), ++cnt, std::sqrt(ss2));
            for (int i = 0; i < m; ++i) printf(" %.0e", F[i]);
            // singular values of the row-normalised Jacobian (one-sided Jacobi on columns of J^T)
            std::vector<std::vector<double>> R(m, std::vector<double>(n));
            std::vector<C> xc(n);
            C Fc[64];
            St<C> Mc;
            for (int k = 0; k < n; ++k) {
                for (int i = 0; i < n; ++i) xc[i] = x[i];
                xc[k] = C(x[k], 1e-40);
                residual(K, xc.data(), Fc, Mc);
                for (int i = 0; i < m; ++i) R[i][k] = Fc[i].imag() * 1e40;
            }
            printf("\n   |grad F_i|:");
            for (auto& v : R) {
                double a = 0;
                for (double u : v) a += u * u;
                a = std::sqrt(a);
                printf(" %.1e", a);
                for (double& u : v) u /= a + 1e-300;
            }
            for (int sw = 0; sw < 60; ++sw)
                for (int a = 0; a < m; ++a)
                    for (int b = a + 1; b < m; ++b) {
                        double aa = 0, bb = 0, ab = 0;
                        for (int k = 0; k < n; ++k) aa += R[a][k] * R[a][k], bb += R[b][k] * R[b][k], ab += R[a][k] * R[b][k];
                        if (std::fabs(ab) < 1e-17 * std::sqrt(aa * bb)) continue;
                        double th = 0.5 * std::atan2(2 * ab, aa - bb), co = std::cos(th), si = std::sin(th);
                        for (int k = 0; k < n; ++k) {
                            double u = R[a][k], v = R[b][k];
                            R[a][k] = co * u + si * v, R[b][k] = -si * u + co * v;
                        }
                    }
            std::vector<double> sv;
            for (auto& v : R) {
                double a = 0;
                for (double u : v) a += u * u;
                sv.push_back(std::sqrt(a));
            }
            std::sort(sv.rbegin(), sv.rend());
            printf("\n   singular values:");
            for (double u : sv) printf(" %.1e", u);
            printf("\n");
        }
        return 0;
    }
    omp_set_num_threads(threads);
    auto t0 = std::chrono::steady_clock::now();
    auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    long starts = 0, hits = 0, iters = 0;
    std::vector<double> fin;
    std::vector<long> dims(40, 0);
    struct Near {
        double f;
        std::vector<double> x;
    };
    std::vector<Near> near;
#pragma omp parallel reduction(+ : iters)
    {
        std::mt19937_64 rng(seed * 104729 + omp_get_thread_num());
        std::uniform_real_distribution<double> U(0, 1);
        std::normal_distribution<double> N(0, 1);
        std::vector<double> loc, x(n), xn, d, J((size_t)m * n), F(m), Fn(m);
        std::vector<Near> ln;
        std::vector<C> xc(n);
        C Fc[64];
        St<double> M;
        St<C> Mc;
        long ls = 0;
        while (el() < tmax && hits < maxsol) {
            for (int i = 0; i < n; ++i) x[i] = 0.7 * N(rng);
            for (int i = 0; i < K.nnode(); ++i) x[i] = lo + (hi - lo) * U(rng);
            if (K.nnull())
                for (int i = 0; i < K.nnull(); ++i) x[K.nnode() + i] = 1e-3 * N(rng);
            for (int i = 0; i < K.nXu(); ++i) x[K.nnode() + K.nnull() + i] *= 2;
            for (int i = 0; i < K.ny(); ++i) x[n - 1 - i] = 0;
            if (K.kap == 3) x[K.nnode() + K.nnull() + K.nXu()] = lo + (hi - lo) * U(rng);
            if (K.th == 2) x[K.nnode() + K.nnull() + K.nXu() + 1] = 0.05 * N(rng);  // nu
            init_rows(K, x);
            auto val = [&](const std::vector<double>& y, std::vector<double>& G) {
                double H[64];
                if (residual(K, y.data(), H, M) < 0) return 1e300;
                double ss = 0, mx = 0;
                for (int i = 0; i < m; ++i) G[i] = H[i], ss += H[i] * H[i];
                for (int i = 1; i <= K.n + 1; ++i) {
                    mx = std::max(mx, std::max(std::fabs(M.b[i]), std::fabs(M.al[i])));
                    for (int j = 1; j < i; ++j) mx = std::max(mx, std::fabs(M.a[i][j]));
                }
                return (mx < amax && std::isfinite(ss)) ? ss : 1e300;
            };
            double ss = val(x, F);
            if (ss > 1e299) continue;
            if (bmax > 0) {  // reject badly scaled starting points (cheap)
                double mx = 0;
                for (int i = 0; i <= K.n + 1; ++i) mx = std::max(mx, std::fabs(M.b[i]));
                for (int i = 1; i <= K.n; ++i) mx = std::max(mx, std::fabs(M.al[i]));
                if (mx > bmax) continue;
            }
            ++ls;
            double mu = 1e-2;
            int stall = 0;
            for (int it = 0; it < maxit && ss > 1e-29; ++it) {
                ++iters;
                for (int k = 0; k < n; ++k) {
                    for (int i = 0; i < n; ++i) xc[i] = x[i];
                    xc[k] = C(x[k], 1e-40);
                    residual(K, xc.data(), Fc, Mc);
                    for (int i = 0; i < m; ++i) J[i * n + k] = Fc[i].imag() * 1e40;
                }
                bool ok = false;
                const double old = ss;
                for (int tr = 0; tr < 9; ++tr) {
                    if (lsq(J, F, m, n, mu, d)) {
                        xn = x;
                        double nd = 0;
                        for (int i = 0; i < n; ++i) nd = std::max(nd, std::fabs(d[i]));
                        double sc = nd > 1.0 ? 1.0 / nd : 1.0;
                        for (int i = 0; i < n; ++i) xn[i] += sc * d[i];
                        double sn = val(xn, Fn);
                        if (sn < ss) {
                            x = xn;
                            F = Fn;
                            ss = sn;
                            mu = std::max(mu * 0.12, 1e-15);
                            ok = true;
                            break;
                        }
                    }
                    mu = std::min(mu * 7, 1e8);
                }
                if (!ok) break;
                stall = ss > 0.8 * old ? stall + 1 : 0;
                if (stall > 25) break;
            }
            double rn = std::sqrt(ss);
            if (rn < rtol) {  // chord refinement with 80-bit residuals: a regular root goes to ~1e-16, a stalled point does not
                std::vector<long double> xl(x.begin(), x.end()), xb;
                long double Fl[64];
                St<long double> Ml;
                long double best = 1e300L;
                for (int it = 0; it < 12; ++it) {
                    residual(K, xl.data(), Fl, Ml);
                    long double s2 = 0;
                    for (int i = 0; i < m; ++i) s2 += Fl[i] * Fl[i];
                    s2 = std::sqrt(s2);
                    if (!(s2 < best * 0.5L)) break;
                    best = s2;
                    xb = xl;
                    if (best < 1e-17L) break;
                    for (int k = 0; k < n; ++k) {
                        for (int i = 0; i < n; ++i) xc[i] = (double)xl[i];
                        xc[k] = C((double)xl[k], 1e-40);
                        residual(K, xc.data(), Fc, Mc);
                        for (int i = 0; i < m; ++i) J[i * n + k] = Fc[i].imag() * 1e40;
                    }
                    for (int i = 0; i < m; ++i) F[i] = (double)Fl[i];
                    if (!lsq(J, F, m, n, 1e-18, d)) break;
                    double nd = 0;
                    for (int i = 0; i < n; ++i) nd = std::max(nd, std::fabs(d[i]));
                    if (nd > 0.05) break;
                    for (int i = 0; i < n; ++i) xl[i] += d[i];
                }
                rn = (double)best;
                if (!xb.empty())
                    for (int i = 0; i < n; ++i) x[i] = (double)xb[i];
            }
            loc.push_back(rn);
            if (dump && rn > 1e-13) {
                if ((int)ln.size() < dump || rn < ln.back().f) {
                    ln.push_back({rn, x});
                    std::sort(ln.begin(), ln.end(), [](const Near& a, const Near& b) { return a.f < b.f; });
                    if ((int)ln.size() > dump) ln.resize(dump);
                }
            }
            if (rn < 1e-13) {
                val(x, F);
                // numerical rank from the row-normalised Gram matrix (Jacobi)
                std::vector<double> G((size_t)m * m, 0.0), rr(m, 0.0);
                for (int i = 0; i < m; ++i) {
                    for (int k = 0; k < n; ++k) rr[i] += J[i * n + k] * J[i * n + k];
                    rr[i] = std::sqrt(rr[i]) + 1e-300;
                }
                for (int i = 0; i < m; ++i)
                    for (int k = 0; k < m; ++k)
                        for (int t = 0; t < n; ++t) G[i * m + k] += J[i * n + t] * J[k * n + t] / rr[i] / rr[k];
                for (int sw = 0; sw < 40; ++sw)
                    for (int p = 0; p < m; ++p)
                        for (int q = p + 1; q < m; ++q) {
                            double g = G[p * m + q];
                            if (std::fabs(g) < 1e-18) continue;
                            double th = 0.5 * std::atan2(2 * g, G[p * m + p] - G[q * m + q]), co = std::cos(th), si = std::sin(th);
                            for (int t = 0; t < m; ++t) {
                                double p1 = G[p * m + t], q1 = G[q * m + t];
                                G[p * m + t] = co * p1 + si * q1, G[q * m + t] = -si * p1 + co * q1;
                            }
                            for (int t = 0; t < m; ++t) {
                                double p1 = G[t * m + p], q1 = G[t * m + q];
                                G[t * m + p] = co * p1 + si * q1, G[t * m + q] = -si * p1 + co * q1;
                            }
                        }
                double emax = 0;
                for (int i = 0; i < m; ++i) emax = std::max(emax, G[i * m + i]);
                int rank = 0;
                for (int i = 0; i < m; ++i) rank += G[i * m + i] > 1e-13 * emax;
                // full tableau, gauge c2
                double A[16][16] = {}, bb[16] = {};
                const int kap = K.kap;
                double c2 = kap == 3 ? 2 * M.g / 3 : (std::fabs(M.x[1]) > 0.05 ? M.x[1] * 2 / 3 : 0.3);
                double ck = kap == 3 ? M.g : c2;
                bb[1] = M.b0;
                A[2][1] = c2;
                if (kap == 3) A[3][2] = M.g * M.g / (2 * c2), A[3][1] = M.g - A[3][2];
                for (int i = 1; i <= K.n + 1; ++i) {
                    bb[kap + i] = M.b[i];
                    A[kap + i][kap] = M.al[i] / ck;
                    double r = M.x[i] - A[kap + i][kap];
                    for (int j = 1; j < i; ++j) A[kap + i][kap + j] = M.a[i][j], r -= M.a[i][j];
                    A[kap + i][1] = r;
                }
                double mx = 0;
                for (int i = 1; i <= s; ++i) {
                    mx = std::max(mx, std::fabs(bb[i]));
                    for (int j = 1; j < i; ++j) mx = std::max(mx, std::fabs(A[i][j]));
                }
#pragma omp critical
                {
                    ++hits;
                    if (n - rank >= 0 && n - rank < 40) ++dims[n - rank];
                    if (hits <= show) {
                        printf("  HIT |F|=%.1e max=%.3f dim=%d g=%.4f  x:", rn, mx, n - rank, M.g);
                        for (int i = 1; i <= K.n; ++i) printf(" %.4f", M.x[i]);
                        printf("  b:");
                        for (int i = 0; i <= K.n + 1; ++i) printf(" %.4f", M.b[i]);
                        printf("\n");
                        fflush(stdout);
                    }
                    if (fo && mx < keep) {
                        fprintf(fo, "{\"s\":%d,\"p\":%d,\"q\":%d,\"struct\":\"minimal%d\",\"max\":%.6g,\"res\":1e-13,\"nullity\":%d,\"x\":[", s, K.p, K.q, kap, mx, n - rank);
                        bool first = true;
                        for (int i = 1; i <= s; ++i)
                            for (int j = 1; j < i; ++j) fprintf(fo, "%s%.17g", first ? "" : ",", A[i][j]), first = false;
                        for (int i = 1; i <= s; ++i) fprintf(fo, ",%.17g", bb[i]);
                        fprintf(fo, "]}\n");
                    }
                }
            }
        }
#pragma omp critical
        {
            starts += ls;
            fin.insert(fin.end(), loc.begin(), loc.end());
            near.insert(near.end(), ln.begin(), ln.end());
        }
    }
    std::sort(fin.begin(), fin.end());
    auto Q = [&](double f) { return fin.empty() ? -1.0 : fin[(size_t)(f * (fin.size() - 1))]; };
    printf("%ld starts, %ld hits (%.2f%%), %.1fs, %.0f starts/s, %.0f iterations/start; |F| best=%.2e q1%%=%.1e q10%%=%.1e q50%%=%.1e\n", starts, hits, 100.0 * hits / std::max(1L, starts), el(), starts / el(),
           (double)iters / std::max(1L, starts), Q(0), Q(.01), Q(.1), Q(.5));
    printf("   dimensions of the hits (without c2):");
    for (int i = 0; i < 40; ++i)
        if (dims[i]) printf("  %d:%ld", i, dims[i]);
    printf("\n");
    if (dump) {
        std::sort(near.begin(), near.end(), [](const Near& a, const Near& b) { return a.f < b.f; });
        for (int i = 0; i < std::min<int>(dump, (int)near.size()); ++i) {
            St<double> M;
            double H[64];
            residual(K, near[i].x.data(), H, M);
            printf("  near |F|=%.3e g=%.4f x:", near[i].f, M.g);
            for (int k = 1; k <= K.n; ++k) printf(" %.5f", M.x[k]);
            printf("  b:");
            for (int k = 0; k <= K.n + 1; ++k) printf(" %.4g", M.b[k]);
            double mx = 0;
            for (int k = 1; k <= K.n + 1; ++k)
                for (int j = 1; j < k; ++j) mx = std::max(mx, std::fabs(M.a[k][j]));
            printf("  max|a|=%.3g\n", mx);
        }
    }
    if (fo) fclose(fo);
}
