// Residual / Jacobian evaluators for PEP(S,P,Q), templated on the scalar type T:
//   double          scalar search / diagnostics
//   V8              8 independent tableaux in one AVX-512 register (lock-step batched search)
//   __float128      113-bit polish (libquadmath, ~34 digits)
// x layout = arena/polisher.py pack_tableau: strictly-lower A row by row, then b.
#pragma once
#include <immintrin.h>
#include <quadmath.h>

#include <cmath>
#include <cstdint>
#include <cstring>

#include "tables_gen.hpp"

namespace pep {

typedef double V8 __attribute__((vector_size(64)));
typedef long long M8 __attribute__((vector_size(64)));
typedef __float128 Q128;

template <class T> inline T bc(double d) { return T(d); }
template <> inline V8 bc<V8>(double d) { return _mm512_set1_pd(d); }
template <class T> inline T ratio(double n, double d) { return T(n) / T(d); }
template <> inline V8 ratio<V8>(double n, double d) { return _mm512_set1_pd(n / d); }
inline double sqrtT(double x) { return std::sqrt(x); }
inline long double sqrtT(long double x) { return std::sqrt(x); }
inline Q128 sqrtT(Q128 x) { return sqrtq(x); }
inline V8 sqrtT(V8 x) { return _mm512_sqrt_pd(x); }

constexpr int ia(int i, int j) { return i * (i - 1) / 2 + j; }  // a_ij, i>j

#define PEP_INL inline __attribute__((always_inline))

// ------------------------------------------------------------------------------------------------
// Shared stage-vector kernels
// ------------------------------------------------------------------------------------------------
template <class T, int S, int Q> struct Stages {
    static constexpr int NA = S * (S - 1) / 2, N = NA + S;
    static constexpr int NTQ = tb::ORD_BEG[Q + 1];  // trees of order <= Q
    static constexpr int NTC = tb::ORD_BEG[Q];      // trees of order <= Q-1 (need A*phi)
    static constexpr int NMQ = tb::MK_BEG[Q];       // marked trees of order <= Q-1
    static constexpr int NMG = tb::MK_BEG[Q - 1];   // marked trees of order <= Q-2 (need A^T L)
    alignas(64) T phi[NTQ][S];
    alignas(64) T Aphi[NTC][S];
    alignas(64) T L[NMQ][S];
    alignas(64) T G[NMG][S];

    PEP_INL void stages(const T* __restrict x) {
        const T one = bc<T>(1.0), zero = bc<T>(0.0);
        for (int i = 0; i < S; i++) phi[0][i] = one;
        for (int t = 0; t < NTQ; t++) {
            const int lo = tb::HT[t];
            if (t) {
                const T* __restrict p = phi[tb::PHI_PREV[t]];
                const T* __restrict c = Aphi[tb::PHI_CHILD[t]];
                for (int i = 0; i < lo && i < S; i++) phi[t][i] = zero;
                for (int i = lo; i < S; i++) phi[t][i] = p[i] * c[i];
            }
            if (t < NTC) {
                for (int i = 0; i <= lo && i < S; i++) Aphi[t][i] = zero;
                for (int i = lo + 1; i < S; i++) {
                    const T* __restrict a = x + ia(i, 0);
                    T acc = a[lo] * phi[t][lo];
                    for (int j = lo + 1; j < i; j++) acc += a[j] * phi[t][j];
                    Aphi[t][i] = acc;
                }
            }
        }
    }
    // cotangents of every marked tree
    PEP_INL void cotangents(const T* __restrict x) {
        const T zero = bc<T>(0.0);
        const T* b = x + NA;
        for (int m = 0; m < NMQ; m++) {
            const int lo = tb::MK_LO[m], hi = S - 1 - tb::MK_DEP[m];  // inclusive support
            const int rt = tb::MK_ROOT[m];
            const T* __restrict f = rt >= 0 ? b : G[tb::MK_SRC[m]];
            const T* __restrict g = rt >= 0 ? phi[rt] : phi[tb::MK_SUB[m]];
            for (int i = 0; i < S; i++) L[m][i] = zero;
            for (int i = lo; i <= hi; i++) L[m][i] = f[i] * g[i];
            if (m < NMG) {
                // G = A^T L :  G[j] = sum_{i>j} a_ij L[i]
                for (int j = 0; j < S; j++) G[m][j] = zero;
                for (int i = (lo > 1 ? lo : 1); i <= hi; i++) {
                    const T* __restrict a = x + ia(i, 0);
                    const T li = L[m][i];
                    for (int j = 0; j < i; j++) G[m][j] += a[j] * li;
                }
            }
        }
    }
    // dst[ia(i,j)] += w * du(t)/da_ij
    PEP_INL void add_duA(int t, T w, T* __restrict dst) const {
        for (int e = tb::E_BEG[t]; e < tb::E_BEG[t + 1]; e++) {
            const int m = tb::E_MK[e], sb = tb::E_SUB[e];
            const int lo = tb::MK_LO[m], hi = S - 1 - tb::MK_DEP[m], jl = tb::HT[sb];
            const T* __restrict l = L[m];
            const T* __restrict f = phi[sb];
            const T ww = w * bc<T>(double(tb::E_MULT[e]));
            for (int i = (lo > jl + 1 ? lo : jl + 1); i <= hi; i++) {
                const T li = ww * l[i];
                T* __restrict d = dst + ia(i, 0);
                for (int j = jl; j < i; j++) d[j] += li * f[j];
            }
        }
    }
    PEP_INL T dotb(const T* __restrict b, int t) const {
        const int lo = tb::HT[t];
        if (lo >= S) return bc<T>(0.0);
        T acc = b[lo] * phi[t][lo];
        for (int i = lo + 1; i < S; i++) acc += b[i] * phi[t][i];
        return acc;
    }
};

// ------------------------------------------------------------------------------------------------
// Optional guiding rows: simplifying assumptions satisfied by whole classes of exact PEP methods
//   TYPE 1  classical  C(2): A c = c^2/2 (stages > I0), D(1): b^T A = b^T (I - C), b_2..b_I0 = 0
//   TYPE 2  kappa      C2k : A c = k/2 c^2 - (k-1)/2 c, D1k: b^T A = b^T((1+k)/2 I - k C), k = 1/(1-c_2)
//           (rows multiplied by 1-c_2, so polynomial).  Every exact p=2 solution found has this form.
//   TYPE 3  paired-defect  C(2) and b_2..b_I0 = 0 as in TYPE 1, but D(1) holds up to  delta (e_k - e_m)  with equal
//           nodes c_k = c_m  (delta free).  Found in the exact PEP(8,6,7), PEP(8,5,7), PEP(11,5..6,8) solutions.
//   TYPE 4  TYPE 1 + C(3) (stages > I0)       TYPE 5  TYPE 3 + C(3)
//   TYPE 6  C(2), C(3), b_2..b_I0 = 0, D(1) free     TYPE 7  C(2), b_2..b_I0 = 0 only     TYPE 8  D(1) only
// D-rows are linear in b, C-rows do not involve b, so variable projection stays exact.
// ------------------------------------------------------------------------------------------------
template <class T, int S, int TYPE, int I0> struct Extra {
    static constexpr int NA = S * (S - 1) / 2, N = NA + S;
    static constexpr bool PAIR = TYPE == 3 || TYPE == 5, HC3 = TYPE >= 4 && TYPE <= 6;
    static constexpr int NC = TYPE == 0 || TYPE == 8 ? 0 : S - (TYPE == 2 ? 2 : I0), ND = TYPE == 0 || TYPE == 6 || TYPE == 7 ? 0 : S;
    static constexpr int NB = TYPE == 0 || TYPE == 2 || TYPE == 8 ? 0 : I0 - 1, NC3 = HC3 ? S - I0 : 0;
    static constexpr int MX = NC + ND + NB + NC3;
    T w = bc<T>(1.0);
    int pk = 0, pm = S - 1;  // TYPE 3: stage pair (0-based) that carries the opposite D(1) defects
    // K rows (d r/d b) and the b-independent part f0:  r = K b + f0
    PEP_INL void krows(const T* x, T (*K)[S], T* f0) const {
        if constexpr (TYPE != 0) {
            const T zero = bc<T>(0.0), half = bc<T>(0.5), one = bc<T>(1.0);
            T c[S];
            c[0] = zero;
            for (int i = 1; i < S; i++) {
                c[i] = zero;
                for (int j = 0; j < i; j++) c[i] += x[ia(i, j)];
            }
            const T s2 = TYPE == 2 ? one - c[1] : one, h2 = TYPE == 2 ? half * c[1] : zero;
            int k = 0;
            for (int i = S - NC; i < S; i++, k++) {
                T f = zero;
                for (int j = 1; j < i; j++) f += x[ia(i, j)] * c[j];
                f0[k] = w * (s2 * f - half * c[i] * c[i] + h2 * c[i]);
                for (int q = 0; q < S; q++) K[k][q] = zero;
            }
            for (int j = 0; j < ND; j++, k++) {
                for (int q = 0; q < j; q++) K[k][q] = zero;
                K[k][j] = -w * (one - h2 - c[j]);
                for (int i = j + 1; i < S; i++) K[k][i] = w * s2 * x[ia(i, j)];
                f0[k] = zero;
            }
            for (int q = 0; q < NB; q++, k++) {
                for (int i = 0; i < S; i++) K[k][i] = zero;
                K[k][q + 1] = w;
                f0[k] = zero;
            }
            for (int i = S - NC3; i < S; i++, k++) {
                T f = zero;
                for (int j = 1; j < i; j++) f += x[ia(i, j)] * c[j] * c[j];
                f0[k] = w * (f - c[i] * c[i] * c[i] * ratio<T>(1.0, 3.0));
                for (int q = 0; q < S; q++) K[k][q] = zero;
            }
            if (PAIR) {  // row(pk) := D_pk + D_pm ,  row(pm) := c_pm - c_pk
                T *a = K[NC + pk], *e = K[NC + pm];
                for (int i = 0; i < S; i++) a[i] += e[i], e[i] = zero;
                f0[NC + pm] = w * (c[pm] - c[pk]);
            }
        }
    }
    // full Jacobian rows (columns A then b)
    PEP_INL void jrows(const T* x, T (*J)[N]) const {
        if constexpr (TYPE != 0) {
            const T zero = bc<T>(0.0), half = bc<T>(0.5), one = bc<T>(1.0);
            const T* b = x + NA;
            T c[S];
            c[0] = zero;
            for (int i = 1; i < S; i++) {
                c[i] = zero;
                for (int j = 0; j < i; j++) c[i] += x[ia(i, j)];
            }
            const T s2 = TYPE == 2 ? one - c[1] : one, h2 = TYPE == 2 ? half * c[1] : zero;
            int k = 0;
            for (int i = S - NC; i < S; i++, k++) {
                T* o = J[k];
                for (int v = 0; v < N; v++) o[v] = zero;
                T f = zero;
                for (int j = 1; j < i; j++) f += x[ia(i, j)] * c[j];
                for (int j = 0; j < i; j++) o[ia(i, j)] = w * (s2 * c[j] - c[i] + h2);
                for (int j = 1; j < i; j++)
                    for (int m = 0; m < j; m++) o[ia(j, m)] += w * s2 * x[ia(i, j)];
                if (TYPE == 2) o[0] += w * (half * c[i] - f);
            }
            for (int j = 0; j < ND; j++, k++) {
                T* o = J[k];
                for (int v = 0; v < N; v++) o[v] = zero;
                T f = zero;
                for (int i = j + 1; i < S; i++) {
                    o[ia(i, j)] = w * s2 * b[i];
                    f += b[i] * x[ia(i, j)];
                    o[NA + i] = w * s2 * x[ia(i, j)];
                }
                for (int m = 0; m < j; m++) o[ia(j, m)] += w * b[j];
                o[NA + j] = -w * (one - h2 - c[j]);
                if (TYPE == 2) o[0] += w * (half * b[j] - f);
            }
            for (int q = 0; q < NB; q++, k++) {
                for (int v = 0; v < N; v++) J[k][v] = zero;
                J[k][NA + q + 1] = w;
            }
            for (int i = S - NC3; i < S; i++, k++) {
                T* o = J[k];
                for (int v = 0; v < N; v++) o[v] = zero;
                for (int j = 0; j < i; j++) o[ia(i, j)] = w * (c[j] * c[j] - c[i] * c[i]);
                for (int j = 1; j < i; j++) {
                    const T g = w * bc<T>(2.0) * x[ia(i, j)] * c[j];
                    for (int m = 0; m < j; m++) o[ia(j, m)] += g;
                }
            }
            if (PAIR) {
                T *a = J[NC + pk], *e = J[NC + pm];
                for (int v = 0; v < N; v++) a[v] += e[v], e[v] = zero;
                for (int j = 0; j < pm; j++) e[ia(pm, j)] = w;
                for (int j = 0; j < pk; j++) e[ia(pk, j)] = -w;
            }
        }
    }
    PEP_INL void rrows(const T* x, T* r) const {
        if constexpr (TYPE != 0) {
            T K[MX][S];
            krows(x, K, r);
            for (int k = 0; k < MX; k++)
                for (int i = 0; i < S; i++) r[k] += K[k][i] * x[NA + i];
        }
    }
};

// ------------------------------------------------------------------------------------------------
// Form L : r = K(A) b - d   (exactly linear in b, needs 2(P+1) > Q)
// ------------------------------------------------------------------------------------------------
template <class T, int S_, int P_, int Q_, int TX = 0, int I0 = 2> struct EvalL : Stages<T, S_, Q_> {
    using B = Stages<T, S_, Q_>;
    using LTb = tb::LT<P_>;
    static constexpr int S = S_, P = P_, Q = Q_;
    static_assert(2 * (P + 1) > Q, "Form L needs 2(p+1) > q");
    static constexpr int NA = B::NA, N = B::N;
    static constexpr int NCL = tb::ORD_BEG[P + 1];
    static constexpr int R0 = LTb::ORD_BEG[P + 1], R1 = LTb::ORD_BEG[Q + 1];
    using X = Extra<T, S_, TX, I0>;
    X ex;
    static constexpr int MB = NCL + (R1 - R0), M = MB + X::MX;
    T C[LTb::NNZ];  // scaled coefficients
    T d[M];         // right-hand side
    T wcl[NCL];     // weights of the classical rows (1 unless set_weights is called)
    alignas(64) T dA[B::NTC][NA];
    alignas(64) T K[M][S];

    EvalL() {
        using D = typename std::conditional<std::is_same<T, V8>::value, double, T>::type;
        for (int k = 0; k < NCL; k++) d[k] = ratio<T>(1.0, tb::GAMMA[k]), wcl[k] = bc<T>(1.0);
        for (int k = R0; k < R1; k++) {
            D nn = 0, rhs = 0;
            for (int e = LTb::BEG[k]; e < LTb::BEG[k + 1]; e++) {
                D c = D(LTb::NUM[e]) / D(LTb::DEN[e]);
                nn += c * c;
            }
            nn = sqrtT(nn);
            for (int e = LTb::BEG[k]; e < LTb::BEG[k + 1]; e++) {
                D c = D(LTb::NUM[e]) / D(LTb::DEN[e]) / nn;
                C[e] = c + T{};
                rhs += c / D(tb::GAMMA[LTb::TREE[e]]);
            }
            d[NCL + k - R0] = rhs + T{};
        }
    }
    void res_K(const T*, T*, bool) {}  // interface parity with EvalH
    // row of order r is multiplied by wt^(r-1)  (search only; changes the metric, not the zero set)
    void set_weights(double wt) {
        for (int k = 0; k < NCL; k++) {
            const double w = std::pow(wt, tb::ORDER[k] - 1);
            wcl[k] = bc<T>(w);
            d[k] = d[k] * w;
        }
        for (int r = P + 1; r <= Q; r++)
            for (int k = LTb::ORD_BEG[r]; k < LTb::ORD_BEG[r + 1]; k++) {
                const double w = std::pow(wt, r - 1);
                for (int e = LTb::BEG[k]; e < LTb::BEG[k + 1]; e++) C[e] = C[e] * w;
                d[NCL + k - R0] = d[NCL + k - R0] * w;
            }
    }
    // K(A): rows of the linear map b -> r + d
    PEP_INL void kmat(const T* __restrict x) {
        this->stages(x);
        for (int k = 0; k < NCL; k++)
            for (int i = 0; i < S; i++) K[k][i] = wcl[k] * this->phi[k][i];
        for (int k = R0; k < R1; k++) {
            T* __restrict o = K[NCL + k - R0];
            for (int i = 0; i < S; i++) o[i] = bc<T>(0.0);
            for (int e = LTb::BEG[k]; e < LTb::BEG[k + 1]; e++) {
                const int t = LTb::TREE[e];
                const T* __restrict f = this->phi[t];
                for (int i = tb::HT[t]; i < S; i++) o[i] += C[e] * f[i];
            }
        }
        if constexpr (TX != 0) {
            T f0[X::MX];
            ex.krows(x, K + MB, f0);
            for (int k = 0; k < X::MX; k++) d[MB + k] = -f0[k];
        }
    }
    __attribute__((noinline)) void res(const T* __restrict x, T* __restrict r) {
        this->stages(x);
        const T* b = x + NA;
        for (int k = 0; k < NCL; k++) r[k] = wcl[k] * this->dotb(b, k) - d[k];
        for (int k = R0; k < R1; k++) {
            T acc = -d[NCL + k - R0];
            for (int e = LTb::BEG[k]; e < LTb::BEG[k + 1]; e++) acc += C[e] * this->dotb(b, LTb::TREE[e]);
            r[NCL + k - R0] = acc;
        }
        ex.rrows(x, r + MB);
    }
    // J[k][0..NA) = d r_k / dA,  J[k][NA..N) = K_k ; call after kmat() (stage vectors valid)
    __attribute__((noinline)) void jac_after_kmat(const T* __restrict x, T* __restrict r, T (*__restrict J)[N]) {
        this->cotangents(x);
        const T* b = x + NA;
        const T zero = bc<T>(0.0), one = bc<T>(1.0);
        for (int t = 0; t < B::NTC; t++) {
            for (int v = 0; v < NA; v++) dA[t][v] = zero;
            this->add_duA(t, one, dA[t]);
        }
        for (int k = 0; k < NCL; k++)
            for (int v = 0; v < NA; v++) J[k][v] = wcl[k] * dA[k][v];
        for (int k = R0; k < R1; k++) {
            T* __restrict o = J[NCL + k - R0];
            for (int v = 0; v < NA; v++) o[v] = zero;
            for (int e = LTb::BEG[k]; e < LTb::BEG[k + 1]; e++) {
                const int t = LTb::TREE[e];
                if (t < B::NTC) {
                    const T c = C[e];
                    const T* __restrict f = dA[t];
                    for (int v = 0; v < NA; v++) o[v] += c * f[v];
                } else
                    this->add_duA(t, C[e], o);
            }
        }
        ex.jrows(x, J + MB);
        for (int k = 0; k < M; k++) {
            T acc = -d[k];
            for (int i = 0; i < S; i++) {
                J[k][NA + i] = K[k][i];
                acc += K[k][i] * b[i];
            }
            r[k] = acc;
        }
    }
    __attribute__((noinline)) void resjac(const T* __restrict x, T* __restrict r, T (*__restrict J)[N]) {
        kmat(x);
        jac_after_kmat(x, r, J);
    }
};

// ------------------------------------------------------------------------------------------------
// Form H : polynomial free-tree conditions, valid for every (P,Q)
// ------------------------------------------------------------------------------------------------
template <class T, int S_, int P_, int Q_, int TX = 0, int I0 = 2> struct EvalH : Stages<T, S_, Q_> {
    using B = Stages<T, S_, Q_>;
    static constexpr int S = S_, P = P_, Q = Q_;
    static constexpr int NA = B::NA, N = B::N;
    static constexpr int NCL = tb::ORD_BEG[P + 1];
    static constexpr int R0 = tb::H_ORD_BEG[P + 1], R1 = tb::H_ORD_BEG[Q + 1];
    using X = Extra<T, S_, TX, I0>;
    X ex;
    static constexpr int MB = NCL + (R1 - R0), M = MB + X::MX;
    T d[M], w[R1 - R0 + 1], u[B::NTQ];
    alignas(64) T du[B::NTQ][N];
    alignas(64) T K[M][S];      // d r / d b at the current point (Gauss-Newton inner solve for b)
    T wcl[NCL];
    void kmat(const T*) {}
    void set_weights(double wt) {
        for (int k = 0; k < NCL; k++) {
            const double q = std::pow(wt, tb::ORDER[k] - 1);
            wcl[k] = bc<T>(q);
            d[k] = d[k] * q;
        }
        for (int r = P + 1; r <= Q; r++)
            for (int k = tb::H_ORD_BEG[r]; k < tb::H_ORD_BEG[r + 1]; k++) w[k - R0] = w[k - R0] * std::pow(wt, r - 1);
    }
    // stage vectors must be valid; b may have changed.  r and K = dr/db
    __attribute__((noinline)) void res_K(const T* __restrict b, T* __restrict r, bool wantK) {
        const T zero = bc<T>(0.0);
        for (int t = 0; t < B::NTQ; t++) u[t] = this->dotb(b, t);
        for (int k = 0; k < NCL; k++) {
            r[k] = wcl[k] * u[k] - d[k];
            if (wantK)
                for (int i = 0; i < S; i++) K[k][i] = wcl[k] * this->phi[k][i];
        }
        for (int k = R0; k < R1; k++) {
            T acc = zero;
            T* __restrict o = K[NCL + k - R0];
            if (wantK)
                for (int i = 0; i < S; i++) o[i] = zero;
            for (int e = tb::H_TBEG[k]; e < tb::H_TBEG[k + 1]; e++) {
                const int f0 = tb::H_FBEG[e], f1 = tb::H_FBEG[e + 1];
                const T c = bc<T>(double(tb::H_COEF[e])) * w[k - R0];
                T p = c;
                for (int f = f0; f < f1; f++) p = p * u[tb::H_FAC[f]];
                acc += p;
                if (wantK)
                    for (int f = f0; f < f1; f++) {
                        T g = c;
                        for (int h = f0; h < f1; h++)
                            if (h != f) g = g * u[tb::H_FAC[h]];
                        const int tt = tb::H_FAC[f];
                        for (int i = tb::HT[tt]; i < S; i++) o[i] += g * this->phi[tt][i];
                    }
            }
            r[NCL + k - R0] = acc;
        }
        if constexpr (TX != 0) {
            ex.krows(b - NA, K + MB, r + MB);
            for (int k = MB; k < M; k++)
                for (int i = 0; i < S; i++) r[k] += K[k][i] * b[i];
        }
    }

    EvalH() {
        for (int k = 0; k < NCL; k++) d[k] = ratio<T>(1.0, tb::GAMMA[k]), wcl[k] = bc<T>(1.0);
        for (int k = R0; k < R1; k++) {
            double s2 = 0;
            for (int e = tb::H_TBEG[k]; e < tb::H_TBEG[k + 1]; e++) s2 += double(tb::H_COEF[e]) * tb::H_COEF[e];
            w[k - R0] = bc<T>(1.0 / std::sqrt(s2));
        }
    }
    __attribute__((noinline)) void res(const T* __restrict x, T* __restrict r) {
        this->stages(x);
        const T* b = x + NA;
        for (int t = 0; t < B::NTQ; t++) u[t] = this->dotb(b, t);
        for (int k = 0; k < NCL; k++) r[k] = wcl[k] * u[k] - d[k];
        for (int k = R0; k < R1; k++) {
            T acc = bc<T>(0.0);
            for (int e = tb::H_TBEG[k]; e < tb::H_TBEG[k + 1]; e++) {
                T p = bc<T>(double(tb::H_COEF[e]));
                for (int f = tb::H_FBEG[e]; f < tb::H_FBEG[e + 1]; f++) p = p * u[tb::H_FAC[f]];
                acc += p;
            }
            r[NCL + k - R0] = acc * w[k - R0];
        }
        ex.rrows(x, r + MB);
    }
    __attribute__((noinline)) void resjac(const T* __restrict x, T* __restrict r, T (*__restrict J)[N]) {
        res(x, r);
        this->cotangents(x);
        const T zero = bc<T>(0.0), one = bc<T>(1.0);
        for (int t = 0; t < B::NTQ; t++) {
            for (int v = 0; v < NA; v++) du[t][v] = zero;
            this->add_duA(t, one, du[t]);
            for (int i = 0; i < S; i++) du[t][NA + i] = this->phi[t][i];
        }
        ex.jrows(x, J + MB);
        for (int k = 0; k < NCL; k++)
            for (int v = 0; v < N; v++) J[k][v] = wcl[k] * du[k][v];
        for (int k = R0; k < R1; k++) {
            T* __restrict o = J[NCL + k - R0];
            for (int v = 0; v < N; v++) o[v] = zero;
            for (int e = tb::H_TBEG[k]; e < tb::H_TBEG[k + 1]; e++) {
                const int f0 = tb::H_FBEG[e], f1 = tb::H_FBEG[e + 1];
                for (int f = f0; f < f1; f++) {
                    T p = bc<T>(double(tb::H_COEF[e])) * w[k - R0];
                    for (int g = f0; g < f1; g++)
                        if (g != f) p = p * u[tb::H_FAC[g]];
                    const T* __restrict dd = du[tb::H_FAC[f]];
                    for (int v = 0; v < N; v++) o[v] += p * dd[v];
                }
            }
        }
    }
};

// ------------------------------------------------------------------------------------------------
// Form R : the referee's own rows (identical ordering / normalisation to arena/polisher.py)
// ------------------------------------------------------------------------------------------------
template <class T, int S_, int P_, int Q_> struct EvalR : Stages<T, S_, Q_> {
    using B = Stages<T, S_, Q_>;
    static constexpr int S = S_, P = P_, Q = Q_;
    static constexpr int NA = B::NA, N = B::N;
    static constexpr int NCL = tb::ORD_BEG[P + 1];
    static constexpr int R0 = tb::R_ORD_BEG[P + 1], R1 = tb::R_ORD_BEG[Q + 1];
    static constexpr int M = NCL + (R1 - R0);
    T u[B::NTQ], v[B::NTQ];
    alignas(64) T dv[B::NTQ][N];

    static PEP_INL T ipow(T a, int n) {
        T r = a;
        for (int k = 1; k < n; k++) r = r * a;
        return r;
    }
    void res(const T* __restrict x, T* __restrict r) { core(x, r, nullptr); }
    void resjac(const T* __restrict x, T* __restrict r, T (*__restrict J)[N]) { core(x, r, J); }

  private:
    __attribute__((noinline)) void core(const T* __restrict x, T* __restrict r, T (*__restrict J)[N]) {
        const T zero = bc<T>(0.0), one = bc<T>(1.0);
        this->stages(x);
        const T* b = x + NA;
        if (J) this->cotangents(x);
        for (int t = 0; t < B::NTQ; t++) {
            u[t] = this->dotb(b, t);
            if (J) {
                for (int q = 0; q < NA; q++) dv[t][q] = zero;
                this->add_duA(t, one, dv[t]);
                for (int i = 0; i < S; i++) dv[t][NA + i] = this->phi[t][i];
            }
        }
        for (int k = 0; k < NCL; k++) {
            r[k] = u[k] - ratio<T>(1.0, tb::GAMMA[k]);
            if (J)
                for (int q = 0; q < N; q++) J[k][q] = dv[k][q];
        }
        for (int t = 0; t < B::NTQ; t++) {
            T acc = u[t];
            for (int m = tb::M_BEG[t]; m < tb::M_BEG[t + 1]; m++) {
                const T c = ratio<T>(tb::M_NUM[m], tb::M_DEN[m]);
                const int f0 = tb::M_FBEG[m], f1 = tb::M_FBEG[m + 1];
                T p = c;
                for (int f = f0; f < f1; f++) p = p * ipow(v[tb::M_FT[f]], tb::M_FP[f]);
                acc = acc - p;
                if (J)
                    for (int f = f0; f < f1; f++) {
                        T g = c * bc<T>(double(tb::M_FP[f]));
                        if (tb::M_FP[f] > 1) g = g * ipow(v[tb::M_FT[f]], tb::M_FP[f] - 1);
                        for (int h = f0; h < f1; h++)
                            if (h != f) g = g * ipow(v[tb::M_FT[h]], tb::M_FP[h]);
                        for (int q = 0; q < N; q++) dv[t][q] = dv[t][q] - g * dv[tb::M_FT[f]][q];
                    }
            }
            v[t] = acc;
        }
        for (int k = R0; k < R1; k++) {
            const T inv = one / sqrtT(bc<T>(double(tb::R_NORM2[k])));
            T acc = zero;
            T* o = J ? J[NCL + k - R0] : nullptr;
            if (J)
                for (int q = 0; q < N; q++) o[q] = zero;
            for (int e = tb::R_BEG[k]; e < tb::R_BEG[k + 1]; e++) {
                const int t = tb::R_TREE[e];
                const T c = ratio<T>(tb::R_COEF[e], tb::SIGMA[t]) * inv;
                acc = acc + c * v[t];
                if (J)
                    for (int q = 0; q < N; q++) o[q] = o[q] + c * dv[t][q];
            }
            r[NCL + k - R0] = acc;
        }
    }
};

// Search form: linear where exact, polynomial otherwise
template <class T, int S, int P, int Q, int TX = 0, int I0 = 2>
using EvalS = typename std::conditional<(2 * (P + 1) > Q), EvalL<T, S, (2 * (P + 1) > Q ? P : 7), (2 * (P + 1) > Q ? Q : 8), TX, I0>,
                                        EvalH<T, S, P, Q, TX, I0>>::type;

// ------------------------------------------------------------------------------------------------
// Rank-one coupled auxiliary block ("super-stage"), found in the exact PEP(10,4,8) solution:
//   stages 2..RM+1 are auxiliary; every later row sees them only through ONE combination
//        a_ij = beta_i * alpha_j ,   j = 2..RM+1 ,  i > RM+1
//   theta = [ auxiliary rows | alpha_2..alpha_{RM+1} | rows i>RM+1: a_i1, beta_i, a_ij (j>RM+1) | b ]
// EvalP exposes the interface of the wrapped evaluator in the coordinates theta (b stays last, so VarPro is untouched).
// ------------------------------------------------------------------------------------------------
template <int S, int RM> struct Param {
    static constexpr int NAX = S * (S - 1) / 2, NX = NAX + S;
    static constexpr int AUX = RM * (RM + 1) / 2;                       // rows 2..RM+1
    static constexpr int row(int i) { const int k = i - RM - 1; return AUX + RM + 2 * k + k * (k - 1) / 2; }  // i 0-based, i > RM
    static constexpr int NA = RM > 0 ? AUX + RM + 2 * (S - RM - 1) + (S - RM - 1) * (S - RM - 2) / 2 : NAX, N = NA + S;
    template <class T> static PEP_INL void tox(const T* th, T* x) {
        if constexpr (RM == 0) {
            for (int v = 0; v < NX; v++) x[v] = th[v];
        } else {
            for (int v = 0; v < AUX; v++) x[v] = th[v];
            const T* al = th + AUX;
            for (int i = RM + 1; i < S; i++) {
                const T* o = th + row(i);
                x[ia(i, 0)] = o[0];
                for (int j = 0; j < RM; j++) x[ia(i, j + 1)] = o[1] * al[j];
                for (int j = RM + 1; j < i; j++) x[ia(i, j)] = o[2 + j - RM - 1];
            }
            for (int i = 0; i < S; i++) x[NAX + i] = th[NA + i];
        }
    }
    // least-squares style projection of a tableau onto the parametrised set
    template <class T> static void fromx(const T* x, T* th) {
        if constexpr (RM == 0) {
            for (int v = 0; v < NX; v++) th[v] = x[v];
        } else {
            for (int v = 0; v < AUX; v++) th[v] = x[v];
            int best = RM + 1;  // alpha from the row with the largest coupling
            T bn = -1;
            for (int i = RM + 1; i < S; i++) {
                T s = 0;
                for (int j = 0; j < RM; j++) s += x[ia(i, j + 1)] * x[ia(i, j + 1)];
                if (s > bn) bn = s, best = i;
            }
            const T nn = bn > 0 ? sqrtT(bn) : T(1);
            for (int j = 0; j < RM; j++) th[AUX + j] = x[ia(best, j + 1)] / nn;
            for (int i = RM + 1; i < S; i++) {
                T* o = th + row(i);
                o[0] = x[ia(i, 0)];
                o[1] = 0;
                for (int j = 0; j < RM; j++) o[1] += x[ia(i, j + 1)] * th[AUX + j];
                for (int j = RM + 1; j < i; j++) o[2 + j - RM - 1] = x[ia(i, j)];
            }
            for (int i = 0; i < S; i++) th[NA + i] = x[NAX + i];
        }
    }
    // chain rule for one Jacobian row
    template <class T> static PEP_INL void pull(const T* th, const T* jx, T* jt) {
        for (int v = 0; v < AUX; v++) jt[v] = jx[v];
        const T* al = th + AUX;
        for (int j = 0; j < RM; j++) jt[AUX + j] = bc<T>(0.0);
        for (int i = RM + 1; i < S; i++) {
            const int o = row(i);
            const T be = th[o + 1];
            jt[o] = jx[ia(i, 0)];
            T s = bc<T>(0.0);
            for (int j = 0; j < RM; j++) {
                s += al[j] * jx[ia(i, j + 1)];
                jt[AUX + j] += be * jx[ia(i, j + 1)];
            }
            jt[o + 1] = s;
            for (int j = RM + 1; j < i; j++) jt[o + 2 + j - RM - 1] = jx[ia(i, j)];
        }
        for (int i = 0; i < S; i++) jt[NA + i] = jx[NAX + i];
    }
};
template <class T, int S_, int P_, int Q_, int TX, int I0, int RM> struct EvalP {
    using In = EvalS<T, S_, P_, Q_, TX, I0>;
    using Pm = Param<S_, RM>;
    static constexpr int S = S_, P = P_, Q = Q_, M = In::M, NX = In::N, NA = Pm::NA, N = Pm::N;
    In in;
    typename In::X& ex = in.ex;
    T (*K)[S_] = in.K;
    T* d = in.d;
    alignas(64) T x[NX], Jx[M][NX];
    void set_weights(double w) { in.set_weights(w); }
    void kmat(const T* th) { Pm::tox(th, x), in.kmat(x); }
    void stages(const T* th) { Pm::tox(th, x), in.stages(x); }
    void res_K(const T* b, T* r, bool wantK) {
        for (int i = 0; i < S; i++) x[Pm::NAX + i] = b[i];
        in.res_K(x + Pm::NAX, r, wantK);
    }
    void res(const T* th, T* r) { Pm::tox(th, x), in.res(x, r); }
    void resjac(const T* th, T* r, T (*J)[N]) {
        Pm::tox(th, x);
        in.resjac(x, r, Jx);
        for (int k = 0; k < M; k++) Pm::pull(th, Jx[k], J[k]);
    }
};
template <class T, int S, int P, int Q, int TX, int I0, int RM>
using EvalG = typename std::conditional<(RM > 0), EvalP<T, S, P, Q, TX, I0, RM>, EvalS<T, S, P, Q, TX, I0>>::type;

}  // namespace pep
