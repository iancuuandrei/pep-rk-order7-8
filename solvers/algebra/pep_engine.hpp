// pep_engine.hpp -- exact-Jacobian Levenberg-Marquardt engine for PEP(s,p,q) systems with
// pluggable structural constraints.  (Island Opus-Algebra)
//
// Residuals:  classical u(tau)-1/gamma(tau) for |tau|<=p, free-tree equations E(T) for orders
// p+1..q (Theorem 1), plus any extra algebraic constraints written with forward-mode duals.
// Gradients of u(tau) use the adjoint recursion over the vertices of tau, so one Jacobian costs
// O(#vertices * s^2) instead of O(#trees * s * n_vars).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#ifdef PEP_QUAD
#include <quadmath.h>
#define REAL __float128
inline REAL Sqrt(REAL x) { return sqrtq(x); }
inline REAL Abs(REAL x) { return fabsq(x); }
inline bool Finite(REAL x) { return finiteq(x); }
inline std::string rstr(REAL x) {
    char b[80];
    quadmath_snprintf(b, sizeof b, "%.34Qg", x);
    return b;
}
inline REAL parse(const std::string& s) { return strtoflt128(s.c_str(), nullptr); }
#else
#define REAL double
inline REAL Sqrt(REAL x) { return std::sqrt(x); }
inline REAL Abs(REAL x) { return std::fabs(x); }
inline bool Finite(REAL x) { return std::isfinite(x); }
inline std::string rstr(REAL x) {
    char b[40];
    snprintf(b, sizeof b, "%.17g", x);
    return b;
}
inline REAL parse(const std::string& s) { return atof(s.c_str()); }
#endif

namespace pep {

inline REAL rat(int p, int q) { return REAL(p) / REAL(q); }

constexpr int SMAX = 13;
#ifndef PEP_NMAX
#define PEP_NMAX 110
#endif
constexpr int NMAX = PEP_NMAX;  // max unknowns (A, b, extras)

struct Tree {
    int order = 0;
    double gamma = 1;
    std::vector<std::pair<int, int>> ch;  // (idx, multiplicity)
};
struct Mono {
    double c;
    std::vector<int> f;
};
struct Eq {
    int r;
    double scale;
    std::vector<Mono> m;
    std::string name;
};

struct Tables {
    std::vector<Tree> t;
    std::vector<Eq> e;
    std::vector<int> upto;  // upto[r] = #trees with order <= r
    bool load(const std::string& path) {
        std::ifstream in(path);
        if (!in) return false;
        int n;
        in >> n;
        t.resize(n);
        upto.assign(16, 0);
        for (auto& x : t) {
            int k;
            in >> x.order >> x.gamma >> k;
            x.ch.resize(k);
            for (auto& c : x.ch) in >> c.first >> c.second;
        }
        for (int r = 0; r < 16; ++r)
            for (auto& x : t) upto[r] += x.order <= r;
        int ne;
        in >> ne;
        e.resize(ne);
        for (auto& q : e) {
            int nm;
            in >> q.r >> q.scale >> nm;
            q.m.resize(nm);
            for (auto& m : q.m) {
                int nf;
                in >> m.c >> nf;
                m.f.resize(nf);
                for (auto& f : m.f) in >> f;
            }
            in >> q.name;
        }
        return true;
    }
};

// ------------------------------------------------------------------ forward dual numbers
struct Dual {
    REAL v;
    int n;
    REAL g[NMAX];
    Dual() : v(0), n(0) {}
    Dual(REAL x) : v(x), n(0) {}
};
inline void dgrow(Dual& a, int n) {
    for (int i = a.n; i < n; ++i) a.g[i] = 0;
    if (n > a.n) a.n = n;
}
inline Dual operator+(const Dual& a, const Dual& b) {
    Dual r;
    r.v = a.v + b.v;
    int lo = std::min(a.n, b.n), hi = std::max(a.n, b.n);
    for (int i = 0; i < lo; ++i) r.g[i] = a.g[i] + b.g[i];
    for (int i = lo; i < hi; ++i) r.g[i] = a.n > b.n ? a.g[i] : b.g[i];
    r.n = hi;
    return r;
}
inline Dual operator-(const Dual& a, const Dual& b) {
    Dual r;
    r.v = a.v - b.v;
    int lo = std::min(a.n, b.n), hi = std::max(a.n, b.n);
    for (int i = 0; i < lo; ++i) r.g[i] = a.g[i] - b.g[i];
    for (int i = lo; i < hi; ++i) r.g[i] = a.n > b.n ? a.g[i] : -b.g[i];
    r.n = hi;
    return r;
}
inline Dual operator-(const Dual& a) { return Dual(0.0) - a; }
inline Dual operator*(const Dual& a, const Dual& b) {
    Dual r;
    r.v = a.v * b.v;
    int lo = std::min(a.n, b.n), hi = std::max(a.n, b.n);
    for (int i = 0; i < lo; ++i) r.g[i] = a.g[i] * b.v + a.v * b.g[i];
    for (int i = lo; i < hi; ++i) r.g[i] = a.n > b.n ? a.g[i] * b.v : a.v * b.g[i];
    r.n = hi;
    return r;
}
inline Dual operator/(const Dual& a, const Dual& b) {
    Dual inv;
    inv.v = 1.0 / b.v;
    inv.n = b.n;
    for (int i = 0; i < b.n; ++i) inv.g[i] = -b.g[i] * inv.v * inv.v;
    return a * inv;
}
inline Dual& operator+=(Dual& a, const Dual& b) {
    dgrow(a, b.n);
    a.v += b.v;
    for (int i = 0; i < b.n; ++i) a.g[i] += b.g[i];
    return a;
}
inline Dual& operator-=(Dual& a, const Dual& b) {
    dgrow(a, b.n);
    a.v -= b.v;
    for (int i = 0; i < b.n; ++i) a.g[i] -= b.g[i];
    return a;
}
inline Dual dpow(const Dual& a, int k) {
    Dual r(1.0);
    for (int i = 0; i < k; ++i) r = r * a;
    return r;
}

// ------------------------------------------------------------------ evaluation workspace
struct Method {
    int s;
    REAL A[SMAX][SMAX];
    REAL b[SMAX];
};

struct Ctx {  // handed to constraint callbacks
    int s;
    Dual A[SMAX][SMAX];
    Dual b[SMAX];
    Dual c[SMAX];
    std::vector<Dual> ex;
};
using ConstraintFn = std::function<void(Ctx&, std::vector<Dual>&)>;

struct Problem {
    const Tables* T = nullptr;
    int s = 0, p = 0, q = 0;
    int nex = 0;               // number of extra scalar unknowns
    ConstraintFn cons;         // may be empty
    std::vector<int> eqs;      // indices into T->e that are active (order p+1..q, minus filtered)
    std::vector<int> cls;      // classical trees active
    double wcons = 1.0;
    std::vector<double> word = std::vector<double>(16, 1.0);  // residual weight per tree order
    void set_weights(double gam) {
        double f = 1;
        for (int r = 1; r < 16; ++r) f *= r, word[r] = std::pow(f, gam);
    }
    std::vector<char> nphi, ndu;   // trees whose phi / gradient are needed
    int ntmax = 0;
    void finalize() {              // call after cls/eqs are final
        nphi.assign(T->t.size(), 0);
        ndu.assign(T->t.size(), 0);
        for (int t : cls) ndu[t] = 1;
        for (int e : eqs)
            for (auto& m : T->e[e].m)
                for (int f : m.f) ndu[f] = 1;
        ntmax = 0;
        for (int i = (int)T->t.size() - 1; i >= 0; --i)
            if (ndu[i]) nphi[i] = 1, ntmax = std::max(ntmax, i + 1);
        for (int i = (int)T->t.size() - 1; i >= 0; --i)
            if (nphi[i])
                for (auto& c : T->t[i].ch) nphi[c.first] = 1;
    }

    int nA() const { return s * (s - 1) / 2; }
    int nvar() const { return nA() + s + nex; }
    static int aidx(int i, int j) { return i * (i - 1) / 2 + j; }

    void init(const Tables& tab, int s_, int p_, int q_) {
        T = &tab;
        s = s_;
        p = p_;
        q = q_;
        eqs.clear();
        cls.clear();
        for (int i = 0; i < (int)tab.t.size(); ++i)
            if (tab.t[i].order <= std::max(p, 1)) cls.push_back(i);
        for (int i = 0; i < (int)tab.e.size(); ++i)
            if (tab.e[i].r > p && tab.e[i].r <= q && tab.e[i].r >= 2) eqs.push_back(i);
    }
};

struct Work {
    std::vector<REAL> phi, Aphi, u, du;  // ntrees*SMAX, ntrees, ntrees*nv
    std::vector<REAL> r, J;              // residual, row-major Jacobian m*n
    int m = 0, n = 0;
    std::vector<Dual> cd;
    Ctx ctx;
};

inline void grad_rec(const Tables& T, int s, const REAL A[SMAX][SMAX], const REAL* phi, const REAL* Aphi,
                     int ti, const REAL* a, REAL* ga) {
    // a = adjoint row-vector at the root of tree ti.  Adds d u/dA into ga (packed strictly lower).
    const Tree& t = T.t[ti];
    int k = (int)t.ch.size();
    if (!k) return;
    REAL w[SMAX], v[SMAX];
    for (int m = 0; m < k; ++m) {
        int cm = t.ch[m].first, mm = t.ch[m].second;
        const REAL* Ap = Aphi + (size_t)cm * SMAX;
        for (int i = 0; i < s; ++i) {
            REAL x = a[i] * mm;
            for (int e = 1; e < mm; ++e) x *= Ap[i];
            w[i] = x;
        }
        for (int l = 0; l < k; ++l)
            if (l != m) {
                const REAL* Al = Aphi + (size_t)t.ch[l].first * SMAX;
                for (int e = 0; e < t.ch[l].second; ++e)
                    for (int i = 0; i < s; ++i) w[i] *= Al[i];
            }
        const REAL* ph = phi + (size_t)cm * SMAX;
        for (int i = 1; i < s; ++i) {
            REAL wi = w[i];
            REAL* g = ga + i * (i - 1) / 2;
            for (int j = 0; j < i; ++j) g[j] += wi * ph[j];
        }
        if (!T.t[cm].ch.empty()) {
            for (int j = 0; j < s; ++j) v[j] = 0;
            for (int i = 1; i < s; ++i)
                for (int j = 0; j < i; ++j) v[j] += w[i] * A[i][j];
            grad_rec(T, s, A, phi, Aphi, cm, v, ga);
        }
    }
}

inline void unpack(const Problem& P, const REAL* x, Method& M) {
    M.s = P.s;
    for (int i = 0; i < P.s; ++i)
        for (int j = 0; j < P.s; ++j) M.A[i][j] = j < i ? x[Problem::aidx(i, j)] : 0.0;
    for (int i = 0; i < P.s; ++i) M.b[i] = x[P.nA() + i];
}

// evaluates residual (and Jacobian when jac) ; returns squared norm
inline REAL evaluate(const Problem& P, const REAL* x, Work& W, bool jac) {
    const Tables& T = *P.T;
    const int s = P.s, nA = P.nA(), n = P.nvar();
    const int nt = P.ntmax;
    Method M;
    unpack(P, x, M);
    W.phi.resize((size_t)T.t.size() * SMAX);
    W.Aphi.resize((size_t)T.t.size() * SMAX);
    W.u.resize(T.t.size());
    for (int ti = 0; ti < nt; ++ti) {
        if (!P.nphi[ti]) continue;
        REAL* ph = &W.phi[(size_t)ti * SMAX];
        REAL* Ap = &W.Aphi[(size_t)ti * SMAX];
        for (int i = 0; i < s; ++i) ph[i] = 1.0;
        for (auto& c : T.t[ti].ch) {
            const REAL* a = &W.Aphi[(size_t)c.first * SMAX];
            for (int e = 0; e < c.second; ++e)
                for (int i = 0; i < s; ++i) ph[i] *= a[i];
        }
        REAL uu = 0;
        for (int i = 0; i < s; ++i) {
            REAL z = 0;
            for (int j = 0; j < i; ++j) z += M.A[i][j] * ph[j];
            Ap[i] = z;
            uu += M.b[i] * ph[i];
        }
        W.u[ti] = uu;
    }
    if (jac) {
        W.du.assign((size_t)nt * n, 0.0);
        for (int ti = 0; ti < nt; ++ti) {
            if (!P.ndu[ti]) continue;
            REAL* g = &W.du[(size_t)ti * n];
            const REAL* ph = &W.phi[(size_t)ti * SMAX];
            for (int i = 0; i < s; ++i) g[nA + i] = ph[i];
            grad_rec(T, s, M.A, W.phi.data(), W.Aphi.data(), ti, M.b, g);
        }
    }
    // constraints
    W.cd.clear();
    if (P.cons) {
        Ctx& C = W.ctx;
        C.s = s;
        for (int i = 0; i < s; ++i) {
            for (int j = 0; j < s; ++j) C.A[i][j] = Dual(0.0);
            C.c[i] = Dual(0.0);
            dgrow(C.c[i], jac ? n : 0);
            for (int j = 0; j < i; ++j) {
                C.A[i][j].v = M.A[i][j];
                if (jac) {
                    dgrow(C.A[i][j], n);
                    C.A[i][j].g[Problem::aidx(i, j)] = 1;
                    C.c[i].g[Problem::aidx(i, j)] = 1;
                }
                C.c[i].v += M.A[i][j];
            }
            C.b[i] = Dual(M.b[i]);
            if (jac) {
                dgrow(C.b[i], n);
                C.b[i].g[nA + i] = 1;
            }
        }
        C.ex.assign(P.nex, Dual(0.0));
        for (int k = 0; k < P.nex; ++k) {
            C.ex[k].v = x[nA + s + k];
            if (jac) {
                dgrow(C.ex[k], n);
                C.ex[k].g[nA + s + k] = 1;
            }
        }
        P.cons(C, W.cd);
    }
    int m = (int)(P.cls.size() + P.eqs.size() + W.cd.size());
    W.m = m;
    W.n = n;
    W.r.resize(m);
    if (jac) W.J.assign((size_t)m * n, 0.0);
    int row = 0;
    for (int ti : P.cls) {
        const REAL wt = P.word[T.t[ti].order];
        W.r[row] = (W.u[ti] - REAL(1) / REAL(T.t[ti].gamma)) * wt;
        if (jac)
            for (int i = 0; i < n; ++i) W.J[(size_t)row * n + i] = W.du[(size_t)ti * n + i] * wt;
        ++row;
    }
    for (int ei : P.eqs) {
        const Eq& E = T.e[ei];
        const REAL esc = E.scale * P.word[E.r];
        REAL acc = 0;
        REAL* Jr = jac ? &W.J[(size_t)row * n] : nullptr;
        for (auto& mo : E.m) {
            REAL pr = mo.c * esc;
            for (int f : mo.f) pr *= W.u[f];
            acc += pr;
            if (jac) {
                int nf = (int)mo.f.size();
                for (int k = 0; k < nf; ++k) {
                    REAL o = mo.c * esc;
                    for (int l = 0; l < nf; ++l)
                        if (l != k) o *= W.u[mo.f[l]];
                    if (o == 0) continue;
                    const REAL* d = &W.du[(size_t)mo.f[k] * n];
                    for (int i = 0; i < n; ++i) Jr[i] += o * d[i];
                }
            }
        }
        W.r[row] = acc;
        ++row;
    }
    for (auto& d : W.cd) {
        W.r[row] = d.v * P.wcons;
        if (jac)
            for (int i = 0; i < d.n; ++i) W.J[(size_t)row * n + i] = d.g[i] * P.wcons;
        ++row;
    }
    REAL ss = 0;
    for (REAL v : W.r) ss += v * v;
    return ss;
}

// ------------------------------------------------------------------ dense helpers
// least squares min ||J d + r||^2 + mu ||D d||^2 through Householder QR of the augmented matrix
inline bool lm_step(const std::vector<REAL>& J, const std::vector<REAL>& r, int m, int n, REAL mu,
                    const std::vector<REAL>& D, std::vector<REAL>& d, std::vector<REAL>& Q) {
    const int M = m + n;
    Q.assign((size_t)M * (n + 1), 0.0);  // column-major
    for (int i = 0; i < m; ++i) {
        const REAL* Ji = &J[(size_t)i * n];
        for (int j = 0; j < n; ++j) Q[(size_t)j * M + i] = Ji[j];
        Q[(size_t)n * M + i] = -r[i];
    }
    REAL sq = Sqrt(mu);
    for (int j = 0; j < n; ++j) Q[(size_t)j * M + m + j] = sq * D[j];
    for (int k = 0; k < n; ++k) {
        REAL* q = &Q[(size_t)k * M];
        int last = m + k + 1;  // rows k..m+k can be nonzero in column k (diag block fills down)
        REAL nn = 0;
        for (int i = k; i < last; ++i) nn += q[i] * q[i];
        nn = Sqrt(nn);
        if (!(nn > 0) || !Finite(nn)) return false;
        REAL al = q[k] > 0 ? -nn : nn;
        REAL vk = q[k] - al;
        REAL vtv = nn * nn - q[k] * q[k] + vk * vk;
        q[k] = vk;
        if (vtv > 0)
            for (int j = k + 1; j <= n; ++j) {
                REAL* w = &Q[(size_t)j * M];
                REAL dt = 0;
                for (int i = k; i < last; ++i) dt += q[i] * w[i];
                dt *= 2.0 / vtv;
                for (int i = k; i < last; ++i) w[i] -= dt * q[i];
            }
        q[k] = al;
    }
    d.assign(n, 0.0);
    for (int k = n - 1; k >= 0; --k) {
        REAL z = Q[(size_t)n * M + k];
        for (int j = k + 1; j < n; ++j) z -= Q[(size_t)j * M + k] * d[j];
        REAL dd = Q[(size_t)k * M + k];
        if (dd == 0) return false;
        d[k] = z / dd;
        if (!Finite(d[k])) return false;
    }
    return true;
}

#ifdef PEP_QUAD
constexpr REAL MUMIN = 1e-66;
constexpr REAL JTOL = 1e-31;
#else
constexpr REAL MUMIN = 1e-30;
constexpr REAL JTOL = 1e-14;
#endif

struct LMOpt {
    int maxit = 400;
    double mu0 = 1e-3;       // initial damping relative to max column norm^2
    REAL tol = 1e-28;      // on squared norm
    REAL big = 60.0;       // abort when max|x| exceeds this
    int stall = 40;          // window for stagnation test
    REAL stallfac = 0.7;   // squared norm must shrink by this factor over the window
    REAL reg = 0.0;        // unused hook
};
struct LMRes {
    REAL ss;
    int it;
    bool ok;
};

inline LMRes lm(const Problem& P, std::vector<REAL>& x, Work& W, const LMOpt& O) {
    int n = P.nvar();
    REAL ss = evaluate(P, x.data(), W, true);
    if (!Finite(ss)) return {1e300, 0, false};
    std::vector<REAL> d, Q, xn(n), D(n, 1.0);
    REAL jm = 0;
    for (int j = 0; j < n; ++j) {
        REAL z = 0;
        for (int i = 0; i < W.m; ++i) z += W.J[(size_t)i * n + j] * W.J[(size_t)i * n + j];
        jm = std::max(jm, z);
    }
    REAL mu = O.mu0 * jm, nu = 2;
    REAL ref = ss;
    int it = 0;
    Work W2;
    for (; it < O.maxit; ++it) {
        if (ss < O.tol) return {ss, it, true};
        if (it && it % O.stall == 0) {
            if (ss > O.stallfac * ref) break;
            ref = ss;
        }
        if (!lm_step(W.J, W.r, W.m, n, mu, D, d, Q)) {
            mu = std::max<REAL>(mu * 10, 1e-14);
            continue;
        }
        REAL mx = 0, dn = 0;
        for (int j = 0; j < n; ++j) {
            xn[j] = x[j] + d[j];
            mx = std::max(mx, Abs(xn[j]));
            dn += d[j] * d[j];
        }
        REAL sn = evaluate(P, xn.data(), W2, false);
        // predicted reduction
        REAL pr = 0;
        for (int i = 0; i < W.m; ++i) {
            REAL z = W.r[i];
            const REAL* Ji = &W.J[(size_t)i * n];
            for (int j = 0; j < n; ++j) z += Ji[j] * d[j];
            pr += z * z;
        }
        REAL pred = ss - pr;
        REAL rho = (ss - sn) / (pred > 0 ? pred : 1e-300);
        if (Finite(sn) && sn < ss) {
            x = xn;
            if (mx > O.big) return {sn, it, false};
            ss = evaluate(P, x.data(), W, true);
            REAL z = 2 * rho - 1;
            mu *= std::max<REAL>(rat(1, 3), 1 - z * z * z);
            if (rho > 0.9) mu *= 0.3;
            mu = std::max<REAL>(mu, MUMIN);
            nu = 2;
            if (dn < MUMIN * REAL(0.01)) break;
        } else {
            mu = std::max<REAL>(mu * nu, 1e-20);
            nu = std::min<REAL>(nu * 2, 1e6);
            if (mu > 1e14) break;
        }
    }
    return {ss, it, ss < O.tol * 100};
}

// singular values of the current Jacobian (one-sided Jacobi, small sizes)
inline std::vector<REAL> singvals(const std::vector<REAL>& J, int m, int n) {
    bool tr = m < n;
    int M = tr ? n : m, N = tr ? m : n;
    std::vector<REAL> a((size_t)M * N);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j) {
            if (tr)
                a[(size_t)i * M + j] = J[(size_t)i * n + j];
            else
                a[(size_t)j * M + i] = J[(size_t)i * n + j];
        }
    for (int sweep = 0; sweep < 60; ++sweep) {
        REAL off = 0;
        for (int p = 0; p < N; ++p)
            for (int q = p + 1; q < N; ++q) {
                REAL al = 0, be = 0, ga = 0;
                REAL *x = &a[(size_t)p * M], *y = &a[(size_t)q * M];
                for (int i = 0; i < M; ++i) {
                    al += x[i] * x[i];
                    be += y[i] * y[i];
                    ga += x[i] * y[i];
                }
                if (Abs(ga) <= JTOL * REAL(0.01) * Sqrt(al * be) || ga == 0) continue;
                off = std::max(off, Abs(ga) / Sqrt(al * be));
                REAL ze = (be - al) / (2 * ga);
                REAL t = (ze > 0 ? 1 : -1) / (Abs(ze) + Sqrt(1 + ze * ze));
                REAL c = 1 / Sqrt(1 + t * t), s = c * t;
                for (int i = 0; i < M; ++i) {
                    REAL u = x[i], v = y[i];
                    x[i] = c * u - s * v;
                    y[i] = s * u + c * v;
                }
            }
        if (off < JTOL) break;
    }
    std::vector<REAL> sv(N);
    for (int p = 0; p < N; ++p) {
        REAL z = 0;
        for (int i = 0; i < M; ++i) z += a[(size_t)p * M + i] * a[(size_t)p * M + i];
        sv[p] = Sqrt(z);
    }
    std::sort(sv.rbegin(), sv.rend());
    return sv;
}
inline int numrank(const std::vector<REAL>& sv, double tol = 1e-9) {
    int r = 0;
    for (REAL x : sv) r += x > tol * sv[0];
    return r;
}

}  // namespace pep
