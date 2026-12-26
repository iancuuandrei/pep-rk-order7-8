// structures.hpp -- composable structural ansaetze (extra algebraic constraints) for PEP systems.
//
// A structure is a '+'-separated token list, e.g.  "def2+dd1"  or  "c2+b2+d1+ai2".
//
//  classical            c2 : (A c)_i   = c_i^2/2  (i>=3)        d1 : (A^T b)_j       = b_j (1-c_j)
//                       c3 : (A c^2)_i = c_i^3/3  (i>=3)        d2 : (A^T (b c))_j   = b_j (1-c_j^2)/2
//                       c3w: same, rows i>=4                     d3 : (A^T (b c^2))_j = b_j (1-c_j^3)/3
//                       b2, b3 : b_2=0 / b_3=0                   ai2 : a_i2 = 0 (i>=4)   ai3 : a_i3 = 0 (i>=5)
//                       k2 / k3: (A^T w)_m = 0 (m=2 / 3) for w = bc, bc^2, bc^3, A^T(bc), A^T(bc^2), A^T A^T(bc),
//                                b.Ac^2 - 2c.A^T(bc)              k2q : sum b_i a_i2^2 = 0
//  PEP-deformed         def2 : A c = c(c-c2)/(2(1-c2))           dd1 : A^T b = -b (c-1+c2/2)/(1-c2)
//                       def3 : A c^2 = P2(c), P2 = k x(x-c2)(x-m), P2(1)=1/3
//                       dd2  : A^T(b c) = b (1-P2'(c))/2
//                       c3d/c4d/c5d : A c^{k-1} = P(c), deg P = k=3/4/5 with free coefficients, rows i>=4
//  relations (Thm 3)    r4   : one   order-4 relation r with phi(r)=0, w_r=0, pi(r)=0
//                       r4x2 : two independent order-4 relations
//                       r3   : one   order-3 relation (equivalent to def2+dd1)
//  equation filters     red1 : drop E(T) whose tree has a pendant path P2     (implied by def2+dd1 / c2+d1)
//                       red2 : additionally drop trees with a cherry branch   (implied by def3+dd2 / c3+d2)
#pragma once
#include <memory>
#include <set>

#include "pep_engine.hpp"

namespace pep {

inline Dual row_dot(Ctx& C, int i, const std::vector<Dual>& v) {
    Dual z(0.0);
    for (int j = 0; j < i; ++j) z += C.A[i][j] * v[j];
    return z;
}
inline Dual col_dot(Ctx& C, int j, const std::vector<Dual>& w) {
    Dual z(0.0);
    for (int i = j + 1; i < C.s; ++i) z += w[i] * C.A[i][j];
    return z;
}
inline std::vector<Dual> mulv(const std::vector<Dual>& a, const std::vector<Dual>& b) {
    std::vector<Dual> r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] * b[i];
    return r;
}
inline std::vector<Dual> matvec(Ctx& C, const std::vector<Dual>& v) {
    std::vector<Dual> r(C.s);
    for (int i = 0; i < C.s; ++i) r[i] = row_dot(C, i, v);
    return r;
}
inline std::vector<Dual> tmatvec(Ctx& C, const std::vector<Dual>& w) {
    std::vector<Dual> r(C.s);
    for (int j = 0; j < C.s; ++j) r[j] = col_dot(C, j, w);
    return r;
}
inline Dual dotv(const std::vector<Dual>& a, const std::vector<Dual>& b) {
    Dual z(0.0);
    for (size_t i = 0; i < a.size(); ++i) z += a[i] * b[i];
    return z;
}

struct StructInfo {
    std::set<std::string> tok;
    int off_def3 = -1, off_r3 = -1, off_r4 = -1, nr4 = 0;
    int off_pi = -1, kpi = 0;      // y . phi(tau) = pi(tau) for |tau| <= kpi  (square regularisation)
    std::vector<int> pit;          // trees used by the pi-conditions
    const Tables* T = nullptr;
    int off_l[7] = {-1, -1, -1, -1, -1, -1, -1}, nl[7] = {0, 0, 0, 0, 0, 0, 0};  // lkxN: N functionals l with l.phi(tau)=0, 2<=|tau|<=k
    int off_cd[6] = {-1, -1, -1, -1, -1, -1};  // c3d/c4d/c5d: (A c^{k-1})_i = P(c_i), deg P = k, rows i>=4, free coefficients
    int off_ec = -1;               // ec2/ec3/ec4: A c^{k-1} = P_k(c) on stages 3..s-1 (last stage exceptional)
    bool phionly = false;          // f4xN: relations of A only (no b, w, pi) -- class sampling
    std::vector<double> norm;  // random normalisation vectors for relations
    bool has(const char* s) const { return tok.count(s) > 0; }
};

inline bool apply_structure(Problem& P, const std::string& name, std::shared_ptr<StructInfo>* info = nullptr) {
    auto I = std::make_shared<StructInfo>();
    std::stringstream ss(name);
    std::string t;
    static const std::set<std::string> known = {"none", "c2", "c3", "c3w", "c4w", "d1", "d2", "d3", "b2", "b3", "b4", "ai2", "ai3",
                                                "def2", "dd1", "def3", "dd2", "r3", "r4", "r4x2", "r4x3", "red1", "red2", "cs1", "sym",
                                                "u3", "c23", "pi3", "pi4", "pi5", "pi4d", "pi5d", "f4", "f4x2", "f4x3", "l5", "l5x2", "l5x3", "l6", "l6x2", "l4", "l4x2", "l4x3", "quad", "ec2", "ec3", "ec4", "k2", "k2q", "k3", "c3d", "c4d", "c5d"};
    while (std::getline(ss, t, '+')) {
        if (!known.count(t)) return false;
        I->tok.insert(t);
    }
    int off = 0;
    if (I->has("def3") || I->has("dd2")) I->off_def3 = off, off += 2;
    if (I->has("r3")) I->off_r3 = off, off += 3;
    I->nr4 = I->has("r4x3") || I->has("f4x3") ? 3 : I->has("r4x2") || I->has("f4x2") ? 2 : I->has("r4") || I->has("f4") ? 1 : 0;
    I->phionly = I->has("f4") || I->has("f4x2") || I->has("f4x3");
    if (I->nr4) I->off_r4 = off, off += 7 * I->nr4;
    I->T = P.T;
    I->kpi = I->has("pi5") || I->has("pi5d") ? 5 : I->has("pi4") || I->has("pi4d") ? 4 : I->has("pi3") ? 3 : 0;
    if (I->kpi) {
        I->off_pi = off, off += P.s;
        bool red = I->has("pi5d") || I->has("pi4d");
        // bad[t]: some non-root vertex carries exactly one child, a leaf  (branch [t])
        std::vector<char> bad(P.T->t.size(), 0);
        for (size_t i = 0; i < P.T->t.size(); ++i)
            for (auto& c : P.T->t[i].ch) {
                const Tree& u = P.T->t[c.first];
                if (bad[c.first] || (u.ch.size() == 1 && u.ch[0].second == 1 && u.ch[0].first == 0)) bad[i] = 1;
            }
        for (size_t i = 0; i < P.T->t.size(); ++i)
            if (P.T->t[i].order <= I->kpi && !(red && bad[i])) I->pit.push_back((int)i);
    }
    if (I->has("ec2") || I->has("ec3") || I->has("ec4")) I->off_ec = off, off += 6;
    if (I->has("c3d")) I->off_cd[3] = off, off += 3;
    if (I->has("c4d")) I->off_cd[4] = off, off += 4;
    if (I->has("c5d")) I->off_cd[5] = off, off += 5;
    for (int k = 4; k <= 6; ++k) {
        std::string b0 = "l" + std::to_string(k);
        I->nl[k] = I->has((b0 + "x3").c_str()) ? 3 : I->has((b0 + "x2").c_str()) ? 2 : I->has(b0.c_str()) ? 1 : 0;
        if (I->nl[k]) I->off_l[k] = off, off += I->nl[k] * (P.s - 1);
    }
    P.nex = off;
    if (info) *info = I;
    if (I->has("red1") || I->has("red2")) {
        std::vector<int> e2;
        for (int i : P.eqs) {
            char f = P.T->e[i].name[0];
            if (f == 'P') continue;
            if (f == 'Q' && I->has("red2")) continue;
            e2.push_back(i);
        }
        P.eqs = e2;
    }
    if (I->has("quad")) {  // keep only the star equations  u(t)^k = k u([t^{k-1}])   (class sampling)
        std::vector<int> e2;
        for (int i : P.eqs) {
            bool star = false;
            for (auto& m : P.T->e[i].m)
                star |= (int)m.f.size() == P.T->e[i].r && std::all_of(m.f.begin(), m.f.end(), [](int f) { return f == 0; });
            if (star) e2.push_back(i);
        }
        P.eqs = e2;
    }
    P.cons = [I](Ctx& C, std::vector<Dual>& out) {
        const int s = C.s;
        std::vector<Dual> one(s, Dual(1.0)), c(C.c, C.c + s), b(C.b, C.b + s);
        std::vector<Dual> c2 = mulv(c, c), c3 = mulv(c2, c), bc = mulv(b, c), bc2 = mulv(b, c2);
        const StructInfo& S = *I;
        const Dual H(0.5), O(1.0);
        if (S.has("c2"))
            for (int i = 2; i < s; ++i) out.push_back(row_dot(C, i, c) - H * c2[i]);
        if (S.has("c3"))
            for (int i = 2; i < s; ++i) out.push_back(row_dot(C, i, c2) - Dual(rat(1, 3)) * c3[i]);
        if (S.has("c3w"))
            for (int i = 3; i < s; ++i) out.push_back(row_dot(C, i, c2) - Dual(rat(1, 3)) * c3[i]);
        if (S.has("c4w"))
            for (int i = 4; i < s; ++i) out.push_back(row_dot(C, i, c3) - Dual(0.25) * c2[i] * c2[i]);
        if (S.has("b2")) out.push_back(b[1]);
        if (S.has("b3")) out.push_back(b[2]);
        if (S.has("b4")) out.push_back(b[3]);
        if (S.has("cs1")) out.push_back(c[s - 1] - O);
        if (S.has("c23")) out.push_back(c[1] - Dual(rat(2, 3)) * c[2]);
        if (S.has("ai2"))
            for (int i = 3; i < s; ++i) out.push_back(C.A[i][1]);
        if (S.has("ai3"))
            for (int i = 4; i < s; ++i) out.push_back(C.A[i][2]);
        if (S.has("d1"))
            for (int j = 0; j < s; ++j) out.push_back(col_dot(C, j, b) - b[j] * (O - c[j]));
        if (S.has("d2"))
            for (int j = 0; j < s; ++j) out.push_back(col_dot(C, j, bc) - H * b[j] * (O - c2[j]));
        if (S.has("d3"))
            for (int j = 0; j < s; ++j) out.push_back(col_dot(C, j, bc2) - Dual(rat(1, 3)) * b[j] * (O - c3[j]));
        if (S.has("sym"))
            for (int i = 0; i < s; ++i) {
                if (i <= s - 1 - i) out.push_back(c[i] + c[s - 1 - i] - O);
                if (i < s - 1 - i) out.push_back(b[i] - b[s - 1 - i]);
            }
        for (int m = 1; m <= 2; ++m)  // k2 / k3: stage m+1 is invisible to the dual vectors that see the C(2) / C(3) defect
            if (S.has(m == 1 ? "k2" : "k3")) {
                auto Atbc = tmatvec(C, bc), Atbc2 = tmatvec(C, bc2), Ac2v = matvec(C, c2);
                std::vector<Dual> mix(s);
                for (int i = 0; i < s; ++i) mix[i] = b[i] * Ac2v[i] - Dual(2.0) * c[i] * Atbc[i];
                std::vector<std::vector<Dual>> ws = {bc, bc2, mulv(b, c3), Atbc, mix, Atbc2, tmatvec(C, Atbc)};
                for (auto& w : ws) out.push_back(col_dot(C, m, w));
            }
        if (S.has("k2q")) {
            Dual z(0.0);
            for (int i = 2; i < s; ++i) z += b[i] * C.A[i][1] * C.A[i][1];
            out.push_back(z);
        }
        Dual om = O - c[1];
        if (S.has("def2"))
            for (int i = 2; i < s; ++i) out.push_back(Dual(2.0) * om * row_dot(C, i, c) - c[i] * (c[i] - c[1]));
        if (S.has("dd1"))
            for (int j = 0; j < s; ++j) out.push_back(om * col_dot(C, j, b) + b[j] * (c[j] - O + H * c[1]));
        if (S.off_def3 >= 0) {
            Dual k = C.ex[S.off_def3], m = C.ex[S.off_def3 + 1];
            out.push_back(k * om * (O - m) - Dual(rat(1, 3)));  // P2(1)=1/3
            if (S.has("def3"))
                for (int i = 2; i < s; ++i) out.push_back(row_dot(C, i, c2) - k * c[i] * (c[i] - c[1]) * (c[i] - m));
            if (S.has("dd2"))
                for (int j = 0; j < s; ++j) {
                    Dual dP = k * (Dual(3.0) * c2[j] - Dual(2.0) * (c[1] + m) * c[j] + c[1] * m);
                    out.push_back(col_dot(C, j, bc) - H * b[j] * (O - dP));
                }
        }
        for (int k = 4; k <= 6; ++k)
            if (S.nl[k]) {
                const Tables& T = *S.T;
                int nt = T.upto[k];
                std::vector<std::vector<Dual>> ph(nt), Ap(nt);
                for (int i = 0; i < nt; ++i) {
                    ph[i] = one;
                    for (auto& ch : T.t[i].ch)
                        for (int e = 0; e < ch.second; ++e) ph[i] = mulv(ph[i], Ap[ch.first]);
                    Ap[i] = matvec(C, ph[i]);
                }
                for (int a = 0; a < S.nl[k]; ++a) {
                    const Dual* la = &C.ex[S.off_l[k] + a * (s - 1)];
                    for (int b1 = 0; b1 <= a; ++b1) {
                        const Dual* lb = &C.ex[S.off_l[k] + b1 * (s - 1)];
                        Dual z(a == b1 ? -1.0 : 0.0);
                        for (int i = 0; i < s - 1; ++i) z += la[i] * lb[i];
                        out.push_back(z);
                    }
                    for (int t = 1; t < nt; ++t) {
                        Dual z(0.0);
                        for (int i = 0; i < s - 1; ++i) z += la[i] * ph[t][i + 1];
                        out.push_back(z);
                    }
                }
            }
        if (S.off_ec >= 0) {
            const Dual* e = &C.ex[S.off_ec];
            for (int i = 2; i < s - 1; ++i) {
                Dual z = c[i] * (c[i] - c[1]);
                if (S.has("ec2")) out.push_back(row_dot(C, i, c) - z * e[0]);
                if (S.has("ec3")) out.push_back(row_dot(C, i, c2) - z * (e[1] + e[2] * c[i]));
                if (S.has("ec4")) out.push_back(row_dot(C, i, c3) - z * (e[3] + e[4] * c[i] + e[5] * c2[i]));
            }
            if (!S.has("ec2")) out.push_back(e[0]);
            if (!S.has("ec3")) out.push_back(e[1]), out.push_back(e[2]);
            if (!S.has("ec4")) out.push_back(e[3]), out.push_back(e[4]), out.push_back(e[5]);
        }
        for (int k = 3; k <= 5; ++k)
            if (S.off_cd[k] >= 0) {
                std::vector<Dual> pw = c;
                for (int e = 2; e < k; ++e) pw = mulv(pw, c);
                for (int i = 3; i < s; ++i) {
                    Dual z = row_dot(C, i, pw), m = c[i];
                    for (int e = 0; e < k; ++e) z -= C.ex[S.off_cd[k] + e] * m, m = m * c[i];
                    out.push_back(z);
                }
            }
        if (S.off_pi >= 0) {
            const Tables& T = *S.T;
            int nt = 0;
            for (int i : S.pit) nt = std::max(nt, i + 1);
            std::vector<char> need(nt, 0);
            for (int i : S.pit) need[i] = 1;
            for (int i = nt - 1; i >= 0; --i)
                if (need[i])
                    for (auto& c : T.t[i].ch) need[c.first] = 1;
            std::vector<std::vector<Dual>> ph(nt), Ap(nt);
            std::vector<Dual> u(nt), y(C.ex.begin() + S.off_pi, C.ex.begin() + S.off_pi + s);
            for (int i = 0; i < nt; ++i) {
                if (!need[i]) continue;
                ph[i] = one;
                Dual pi(1.0);
                for (auto& ch : T.t[i].ch)
                    for (int e = 0; e < ch.second; ++e) ph[i] = mulv(ph[i], Ap[ch.first]), pi = pi * u[ch.first];
                Ap[i] = matvec(C, ph[i]);
                u[i] = dotv(b, ph[i]);
                if (std::find(S.pit.begin(), S.pit.end(), i) != S.pit.end()) out.push_back(dotv(y, ph[i]) - pi);
            }
        }
        if (S.off_r3 >= 0 || S.off_r4 >= 0) {
            // phi, w, pi of the trees  t2=[t], t3a=[[t]], t3b=[t,t], t4a=[[[t]]], t4b=[[t,t]], t4c=[t,[t]], t4d=[t,t,t]
            auto Ac = matvec(C, c);
            auto Ac2 = matvec(C, c2);
            auto AAc = matvec(C, Ac);
            Dual u2 = dotv(b, c), u3a = dotv(b, Ac), u3b = dotv(b, c2);
            auto Atb = tmatvec(C, b);
            std::vector<Dual> G2(s), Atbc = tmatvec(C, bc), G3a(s), G3b(s);
            Dual u1(0.0);
            for (int i = 0; i < s; ++i) u1 += b[i];
            for (int i = 0; i < s; ++i) G2[i] = u1 * b[i] - Atb[i];
            auto AtG2 = tmatvec(C, G2);
            for (int i = 0; i < s; ++i) {
                G3a[i] = u2 * b[i] - AtG2[i];
                G3b[i] = u1 * u1 * b[i] - Dual(2.0) * Atbc[i];
            }
            std::vector<std::vector<Dual>> ph = {c, Ac, c2, AAc, Ac2, mulv(c, Ac), c3};
            std::vector<std::vector<Dual>> w(7, std::vector<Dual>(s));
            for (int i = 0; i < s; ++i) {
                w[0][i] = b[i];
                w[1][i] = G2[i];
                w[2][i] = Dual(2.0) * bc[i];
                w[3][i] = G3a[i];
                w[4][i] = G3b[i];
                w[5][i] = b[i] * Ac[i] + G2[i] * c[i];
                w[6][i] = Dual(3.0) * bc2[i];
            }
            std::vector<Dual> pi = {u1, u2, u1 * u1, u3a, u3b, u1 * u2, u1 * u1 * u1};
            auto rel = [&](int off0, int nt) {
                Dual nr(0.0), pr(0.0);
                for (int k = 0; k < nt; ++k) {
                    nr += C.ex[off0 + k] * C.ex[off0 + k];
                    pr += C.ex[off0 + k] * pi[k];
                }
                out.push_back(nr - O);
                if (!S.phionly) out.push_back(pr);
                for (int i = 1; i < s; ++i) {
                    Dual z(0.0);
                    for (int k = 0; k < nt; ++k) z += C.ex[off0 + k] * ph[k][i];
                    out.push_back(z);
                }
                for (int i = 0; i < s && !S.phionly; ++i) {
                    Dual z(0.0);
                    for (int k = 0; k < nt; ++k) z += C.ex[off0 + k] * w[k][i];
                    out.push_back(z);
                }
            };
            if (S.off_r3 >= 0) rel(S.off_r3, 3);
            for (int k = 0; k < S.nr4; ++k) rel(S.off_r4 + 7 * k, 7);
            for (int k = 0; k < S.nr4; ++k)
                for (int l = 0; l < k; ++l) {
                    Dual z(0.0);
                    for (int m = 0; m < 7; ++m) z += C.ex[S.off_r4 + 7 * k + m] * C.ex[S.off_r4 + 7 * l + m];
                    out.push_back(z);
                }
        }
    };
    return true;
}

inline void init_point(const Problem& P, const std::string& st, std::mt19937_64& rng, double sigA, std::vector<REAL>& x) {
    std::normal_distribution<double> N(0, 1);
    std::uniform_real_distribution<double> U(0, 1);
    int s = P.s;
    x.assign(P.nvar(), 0.0);
    double sg = sigA * std::pow(3.0, 2 * U(rng) - 1);
    std::vector<double> c(s, 0.0);
    for (int i = 1; i < s; ++i) c[i] = U(rng) * 1.1 - 0.05;
    if (U(rng) < 0.5) std::sort(c.begin(), c.end());
    for (int i = 1; i < s; ++i) {
        double sum = 0;
        for (int j = 0; j < i; ++j) {
            double v = sg * N(rng);
            x[Problem::aidx(i, j)] = v;
            sum += v;
        }
        double fix = (c[i] - sum) / i;
        for (int j = 0; j < i; ++j) x[Problem::aidx(i, j)] += fix;
    }
    double sb = 0;
    for (int i = 0; i < s; ++i) {
        double v = 1.0 / s + 0.3 * sg * N(rng);
        x[P.nA() + i] = v;
        sb += v;
    }
    for (int i = 0; i < s; ++i) x[P.nA() + i] += (1 - sb) / s;
    for (int k = 0; k < P.nex; ++k) x[P.nA() + s + k] = 0.5 * N(rng);
}

// Gauss-Newton on the extra unknowns only (A, b frozen): consistent start for y / relation coefficients
inline void fit_extras(const Problem& P, std::vector<REAL>& x, Work& W, int its = 1, double damp = 1e-8) {
    if (!P.nex) return;
    const int n0 = P.nA() + P.s, ne = P.nex;
    std::vector<REAL> Js, d, Q, D(ne, 1.0);
    for (int it = 0; it < its; ++it) {
        evaluate(P, x.data(), W, true);
        Js.resize((size_t)W.m * ne);
        for (int i = 0; i < W.m; ++i)
            for (int j = 0; j < ne; ++j) Js[(size_t)i * ne + j] = W.J[(size_t)i * W.n + n0 + j];
        if (!lm_step(Js, W.r, W.m, ne, damp, D, d, Q)) return;
        for (int j = 0; j < ne; ++j) x[n0 + j] += d[j];
    }
}

}  // namespace pep