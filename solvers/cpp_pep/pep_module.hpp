// "Module relations" that hide behind the double roots of the 10-stage order-8 family with a rank-one auxiliary pair (found
// numerically with dblsvd / relsearch).  With r4 = (b C) A, r5 = (b C^2) A (row vectors), S equations each:
//   (1)  sum_{k<=3} l_k b C^k + l4 r4 + l5 r5 + l6 r4 A                        = 0      <=> {1,c,c^2,c^3,d2,d3,M*d2} dependent
//   (2)  sum_{k<=3} m_k b C^k + m4 r4 + m5 r5 + m6 r4 C + m7 b o (A c^2)       = 0      <=> w + k C d2 in span{1,c,c^2,c^3,d2,d3}
// (d2, d3 = D(2), D(3) defects, w = C(3) defect).  The raw order conditions contain the two defects p, q only through the products
// p^2 = p q = q^2 = 0 (fat point); with both relations imposed the root is regular and Newton converges quadratically.
// Unknowns (theta, l, m); rows = EvalG rows + 2 S relation rows + |l|^2 = 1, |m|^2 = 1.
#pragma once
#include "pep_common.hpp"

namespace pep {
constexpr int KL1 = 7, KL2 = 8, KLAM = KL1 + KL2;

// row vectors of both relations: R[0..6] first, R[7..14] second
template <class T, int S> PEP_INL void module_rows(const T* x, T (*R)[S], T* c, T* ac2) {
    constexpr int NA = S * (S - 1) / 2;
    const T* b = x + NA;
    for (int i = 0; i < S; i++) {
        T s = bc<T>(0.0), q = bc<T>(0.0);
        for (int j = 0; j < i; j++) s += x[ia(i, j)], q += x[ia(i, j)] * c[j] * c[j];
        c[i] = s, ac2[i] = q;
        R[0][i] = b[i], R[1][i] = b[i] * s, R[2][i] = R[1][i] * s, R[3][i] = R[2][i] * s;
    }
    auto tA = [&](const T* r, T* o) {
        for (int j = 0; j < S; j++) {
            T s = bc<T>(0.0);
            for (int i = j + 1; i < S; i++) s += r[i] * x[ia(i, j)];
            o[j] = s;
        }
    };
    tA(R[1], R[4]), tA(R[2], R[5]), tA(R[4], R[6]);
    for (int k = 0; k < 6; k++) for (int j = 0; j < S; j++) R[KL1 + k][j] = R[k][j];
    for (int j = 0; j < S; j++) R[KL1 + 6][j] = R[4][j] * c[j], R[KL1 + 7][j] = b[j] * ac2[j];
}

template <class T, int S_, int P_, int Q_, int TX, int I0, int RM> struct EvalM {
    using In = EvalG<T, S_, P_, Q_, TX, I0, RM>;
    using Pm = Param<S_, RM>;
    static constexpr int S = S_, P = P_, Q = Q_, NT = In::N, NX = Pm::NX, NAX = Pm::NAX, N = NT + KLAM, MI = In::M, M = MI + 2 * S_ + 2;
    In in;
    double wm = 1.0;   // weight of the relation rows
    alignas(64) T x[NX], R[KLAM][S_], c[S_], ac2[S_], JI[MI][NT], Jr[NX], Jt[NT];
    void rows(const T* th, T* r) {
        const T *l = th + NT, *m = l + KL1;
        Pm::tox(th, x);
        module_rows<T, S>(x, R, c, ac2);
        T n1 = bc<T>(-1.0), n2 = bc<T>(-1.0);
        for (int j = 0; j < S; j++) {
            T s = bc<T>(0.0), q = bc<T>(0.0);
            for (int k = 0; k < KL1; k++) s += l[k] * R[k][j];
            for (int k = 0; k < KL2; k++) q += m[k] * R[KL1 + k][j];
            r[MI + j] = bc<T>(wm) * s, r[MI + S + j] = bc<T>(wm) * q;
        }
        for (int k = 0; k < KL1; k++) n1 += l[k] * l[k];
        for (int k = 0; k < KL2; k++) n2 += m[k] * m[k];
        r[MI + 2 * S] = n1, r[MI + 2 * S + 1] = n2;
    }
    void res(const T* th, T* r) { in.res(th, r), rows(th, r); }
    void resjac(const T* th, T* r, T (*J)[N]) {
        in.resjac(th, r, JI);
        const T zero = bc<T>(0.0), two = bc<T>(2.0), w = bc<T>(wm);
        for (int k = 0; k < MI; k++) {
            for (int v = 0; v < NT; v++) J[k][v] = JI[k][v];
            for (int v = NT; v < N; v++) J[k][v] = zero;
        }
        rows(th, r);
        const T* b = x + NAX;
        T A2[S][S];
        for (int m = 0; m < S; m++)
            for (int j = 0; j < S; j++) {
                T s = zero;
                for (int i = j + 1; i < m; i++) s += x[ia(m, i)] * x[ia(i, j)];
                A2[m][j] = s;
            }
        auto a = [&](int i, int j) { return i > j ? x[ia(i, j)] : zero; };
        for (int rel = 0; rel < 2; rel++) {
            const T* l = th + NT + (rel ? KL1 : 0);
            const T l6 = rel ? zero : l[6], m6 = rel ? l[6] : zero, m7 = rel ? l[7] : zero;
            const int kk = rel ? KL2 : KL1, off = rel ? KL1 : 0;
            for (int j = 0; j < S; j++) {
                const T f4 = l[4] + m6 * c[j];  // coefficient of r4_j
                for (int m = 0; m < S; m++) {
                    const T cm = c[m], bm = b[m];
                    // derivative with respect to c_m (c = A 1)
                    T dc = bm * (f4 * a(m, j) + l[5] * two * cm * a(m, j) + l6 * A2[m][j]) + m7 * b[j] * a(j, m) * two * cm;
                    if (j == m) dc += bm * (l[1] + two * l[2] * cm + bc<T>(3.0) * l[3] * cm * cm) + m6 * R[4][j];
                    for (int n = 0; n < m; n++) {
                        T d = dc + l6 * bm * cm * a(n, j);
                        if (j == n) d += f4 * bm * cm + l[5] * bm * cm * cm + l6 * R[4][m];
                        if (j == m) d += m7 * bm * c[n] * c[n];
                        Jr[ia(m, n)] = w * d;
                    }
                    T db = cm * (f4 * a(m, j) + l[5] * cm * a(m, j) + l6 * A2[m][j]);
                    if (j == m) db += l[0] + cm * (l[1] + cm * (l[2] + cm * l[3])) + m7 * ac2[m];
                    Jr[NAX + m] = w * db;
                }
                const int row = MI + rel * S + j;
                if constexpr (RM > 0) Pm::pull(th, Jr, Jt);
                else for (int v = 0; v < NT; v++) Jt[v] = Jr[v];
                for (int v = 0; v < NT; v++) J[row][v] = Jt[v];
                for (int v = NT; v < N; v++) J[row][v] = zero;
                for (int k = 0; k < kk; k++) J[row][NT + off + k] = w * R[off + k][j];
            }
        }
        for (int rel = 0; rel < 2; rel++) {
            const int row = MI + 2 * S + rel;
            for (int v = 0; v < N; v++) J[row][v] = zero;
            for (int k = rel ? KL1 : 0; k < (rel ? KLAM : KL1); k++) J[row][NT + k] = two * th[NT + k];
        }
    }
};

// (l, m) = right singular vectors of the smallest singular values of the two relation matrices; sig[2] = sigma_min/sigma_max
template <int S, class T> void module_lambda(const T* x, T* lam, double* sig) {
    T R[KLAM][S], c[S], ac2[S];
    module_rows<T, S>(x, R, c, ac2);
    for (int rel = 0; rel < 2; rel++) {
        const int K = rel ? KL2 : KL1, off = rel ? KL1 : 0;
        std::vector<T> B(S * K), sv(K), V(K * K), U(K * S);
        for (int j = 0; j < S; j++) for (int k = 0; k < K; k++) B[j * K + k] = R[off + k][j];
        jacobi_svd<T>(B.data(), S, K, sv.data(), V.data(), U.data());
        for (int k = 0; k < K; k++) lam[off + k] = V[(K - 1) * K + k];
        sig[rel] = double(sv[K - 1] / sv[0]);
    }
}

// Gauss-Newton with a truncated-SVD (min-norm) step: singular values below cut*sv0 are the tangent space of the solution variety.
// Unlike LM no damping competes with small-but-nonzero singular values (~1e-7).  Returns the final |F|.
template <class E> double newton_svd(E& ev, Q128* y, int maxit, double cut = 1e-14, double tol = 1e-33, int* rank = nullptr, double* svmin = nullptr) {
    constexpr int N = E::N, M = E::M;
    std::vector<Q128> r(M), J(M * N), sv(N), V(N * N), U(N * M), z(N), rz(M);
    auto nrm = [](const std::vector<Q128>& v) { Q128 q = 0; for (auto& e : v) q += e * e; return double(sqrtq(q)); };
    ev.resjac(y, r.data(), reinterpret_cast<Q128(*)[N]>(J.data()));
    double c = nrm(r);
    for (int it = 0; it < maxit && c > tol; it++) {
        jacobi_svd<Q128>(J.data(), M, N, sv.data(), V.data(), U.data());
        std::vector<Q128> d(N, Q128(0));
        int rk = 0;
        for (int i = 0; i < N; i++) {
            if (!(sv[i] > Q128(cut) * sv[0])) break;
            rk++;
            Q128 p = 0;
            for (int k = 0; k < M; k++) p += U[i * M + k] * r[k];
            p /= sv[i];
            for (int j = 0; j < N; j++) d[j] -= p * V[i * N + j];
        }
        if (rank) *rank = rk;
        if (svmin) *svmin = double(sv[rk - 1] / sv[0]);
        double a = 1;
        bool ok = false;
        for (int h = 0; h < 6; h++, a *= 0.25) {
            for (int j = 0; j < N; j++) z[j] = y[j] + Q128(a) * d[j];
            ev.res(z.data(), rz.data());
            const double cz = nrm(rz);
            if (cz < c) { ok = true; break; }
        }
        if (!ok) break;
        for (int j = 0; j < N; j++) y[j] = z[j];
        const double old = c;
        ev.resjac(y, r.data(), reinterpret_cast<Q128(*)[N]>(J.data()));
        c = nrm(r);
        if (c > 0.7 * old && it > 6) break;
    }
    return c;
}

// True local dimension of the solution variety in TABLEAU space at a regularised root y = (theta, l, m): null space of the augmented
// Jacobian (quad SVD, largest gap) mapped through d(tableau)/d(theta), which removes the alpha/beta scaling gauge.
template <int S, int P, int Q, int TX, int I0, int RM> int true_dim(const Q128* y, double* gap = nullptr) {
    using Em = EvalM<Q128, S, P, Q, TX, I0, RM>;
    using Pm = Param<S, RM>;
    constexpr int N = Em::N, M = Em::M, NT = Em::NT, NX = Pm::NX;
    auto em = std::make_unique<Em>();
    std::vector<Q128> r(M), J(M * N), sv(N), V(N * N), U(N * M);
    em->resjac(y, r.data(), reinterpret_cast<Q128(*)[N]>(J.data()));
    jacobi_svd<Q128>(J.data(), M, N, sv.data(), V.data(), U.data());
    int rk = N;
    double g = 0;
    for (int i = 1; i < N; i++) {
        const double b = double(sv[i] / sv[0]), a = double(sv[i - 1] / sv[0]);
        const double q = std::log10(a + 1e-40) - std::log10(b + 1e-40);
        if (b < 1e-9 && q > g) g = q, rk = i;
    }
    if (gap) *gap = g;
    const int d = N - rk;
    if (d <= 0) return 0;
    std::vector<Q128> D(NX * d), s2(d), V2(d * d), U2(d * NX), tp(NT), tm(NT), xp(NX), xm(NX);
    const Q128 h = 1e-12;
    for (int q = 0; q < d; q++) {
        for (int i = 0; i < NT; i++) tp[i] = y[i] + h * V[(rk + q) * N + i], tm[i] = y[i] - h * V[(rk + q) * N + i];
        Pm::tox(tp.data(), xp.data()), Pm::tox(tm.data(), xm.data());
        for (int i = 0; i < NX; i++) D[i * d + q] = (xp[i] - xm[i]) / (2 * h);
    }
    jacobi_svd<Q128>(D.data(), NX, d, s2.data(), V2.data(), U2.data());
    int k = 0;
    for (int q = 0; q < d; q++) k += double(s2[q]) > 1e-9 * double(s2[0]);
    return k;
}

// second search stage in double: LM on the relation-augmented system started from a (near-)minimum of the raw system.
// returns |F| ; th (NT values) is overwritten by the end point
template <int S, int P, int Q, int TX, int I0, int RM> double stage2_module(double* th, int maxit, double tol, double* sig = nullptr) {
    using Em = EvalM<double, S, P, Q, TX, I0, RM>;
    using Pm = Param<S, RM>;
    static thread_local std::unique_ptr<Em> em = std::make_unique<Em>();
    alignas(64) double y[Em::N], x[Pm::NX];
    for (int i = 0; i < Em::NT; i++) y[i] = th[i];
    Pm::tox(th, x);
    double sg[2];
    module_lambda<S, double>(x, y + Em::NT, sg);
    if (sig) sig[0] = sg[0], sig[1] = sg[1];
    const double c = lm_polish<double, Em>(*em, y, maxit, tol);
    for (int i = 0; i < Em::NT; i++) th[i] = y[i];
    return c;
}

// polish theta0 on the augmented system; accept only on the referee's own rows
template <int S, int P, int Q, int TX, int I0, int RM>
bool finalize_module(const Q128* th0, Record& R, double accept = 1e-30, double* last = nullptr, std::vector<Q128>* thout = nullptr, double* sig = nullptr) {
    using Em = EvalM<Q128, S, P, Q, TX, I0, RM>;
    using Pm = Param<S, RM>;
    static thread_local std::unique_ptr<Em> em = std::make_unique<Em>();
    std::vector<Q128> y(Em::N), x(Pm::NX);
    for (int i = 0; i < Em::NT; i++) y[i] = th0[i];
    Pm::tox(th0, x.data());
    double sg[2];
    module_lambda<S, Q128>(x.data(), &y[Em::NT], sg);
    if (sig) sig[0] = sg[0], sig[1] = sg[1];
    double c = lm_polish<Q128, Em>(*em, y.data(), 25, 2e-33);
    if (c > 1e-32 && c < 1e-6) c = newton_svd(*em, y.data(), 8);
    if (last) *last = c;
    Pm::tox(y.data(), x.data());
    if (thout) thout->assign(y.begin(), y.end());
    const bool ok = referee_gate<S, P, Q>(x, R, accept);
    if (ok) R.dim = true_dim<S, P, Q, TX, I0, RM>(y.data());
    return ok;
}
}  // namespace pep
