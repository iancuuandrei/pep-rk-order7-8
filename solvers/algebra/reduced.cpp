// reduced.cpp -- PEP solver in analytically eliminated coordinates (THEORY_REPORT.md, section "Explicit
// parametrisations").  Every point of the search space satisfies the simplifying assumptions EXACTLY.
//
//   reduced --mode def  --s 7 --p 2 --q 7     deformed C(2)+D(1):  P(x)=x(x-c2)/(2(1-c2)),  c_s=1-c2/2
//   reduced --mode cls  --s 8 --p 4 --q 7     classical C(2) (rows>=3), b2=0, D(1),         c_s=1
//   reduced --mode cls8 --s 10 --p 5 --q 8    same with b2=b3=0, a_i2=0 (i>=4)
//   reduced --mode ker  --s 10 --p 4 --q 8    cls8 + kernel-deformed C(3) on rows >= 4:  A c^2 = P2(c),
//                                             P2 = x^3/3 + theta x(x-1)(2x-1), theta from (c3,c4)   (--theta0 1: classical C(3), c3=2c4/3)
//
// unknowns   theta = (c_2..c_{s-1};  free entries of rows 3..s-1;  surplus weights;  y)
// eliminated b        : quadrature  sum b_i c_i^{k-1} = 1/k          (Vandermonde solve)
//            rows     : a_i1 from the row sum, a_{i,piv} from (Ac)_i = P(c_i)
//            last row : a_sj = [ b_j (1-P'(c_j)) - sum_{j<i<s} b_i a_ij ] / b_s
// residuals  E(T) for free trees without pendant path (5 for q=7, 14 for q=8), left-over quadrature,
//            kernel-stage conditions (cls: 7+1 for stage 2, cls8: 7 for stage 3),
//            y.phi(tau) = pi(tau), |tau|<=5 (q=8: turns the double roots into regular ones).
#define PEP_NMAX 64
#include <omp.h>

#include <chrono>
#include <memory>

#include "pep_engine.hpp"
using namespace pep;

static std::string arg(int argc, char** argv, const char* k, const char* d) {
    for (int i = 1; i + 1 < argc; ++i)
        if (!std::strcmp(argv[i], k)) return argv[i + 1];
    return d;
}

struct Red {
    const Tables* T = nullptr;
    int s = 0, p = 0, q = 0, mode = 0;  // 0 def, 1 cls, 2 cls8
    bool ker = false, th0 = false;      // mode 2 with deformed C(3) on rows >= 4 ; theta = 0
    bool pi = false;
    std::vector<int> bs, sol, fre;  // stages with weight, solved ones, free ones
    std::vector<int> eq, cl, pit;
    std::vector<char> need, needA;
    int n0 = 0, n = 0, nt = 0;
    double word[16];
    std::vector<int> cols(int i) const {  // admissible columns of row i (0-based)
        std::vector<int> c;
        for (int j = 0; j < i; ++j)
            if (!(mode == 2 && j == 1 && i >= 3)) c.push_back(j);
        return c;
    }
    void init(const Tables& tab, int s_, int p_, int q_, int mode_, bool pi_, double wexp) {
        T = &tab, s = s_, p = p_, q = q_, mode = mode_, pi = pi_;
        bs.clear();
        for (int i = 0; i < s; ++i)
            if (!(mode >= 1 && i == 1) && !(mode == 2 && i == 2)) bs.push_back(i);
        int ns = std::min<int>(q, bs.size());
        sol.clear(), fre.clear();
        int nf = (int)bs.size() - ns;  // surplus weights: interior stages just before the last one
        for (int k = 0; k < (int)bs.size(); ++k) (k >= (int)bs.size() - 1 - nf && k < (int)bs.size() - 1 ? fre : sol).push_back(bs[k]);
        n0 = s - 2 - (th0 ? 1 : 0) - (mode == 2 ? 1 : 0);  // mode 2: c_2 is a gauge parameter, fixed to 2 c_3/3
        for (int i = 2; i < s - 1; ++i) n0 += (int)cols(i).size() - (ker && i >= 4 ? 3 : 2);
        n0 += (int)fre.size();
        n = n0 + (pi ? s : 0);
        double f = 1;
        word[0] = 1;
        for (int r = 1; r < 16; ++r) f *= r, word[r] = std::pow(f, wexp);
        for (int i = 0; i < (int)tab.e.size(); ++i) {
            auto& e = tab.e[i];
            if (e.r > q || e.name[0] == 'P') continue;
            bool star = false;
            for (auto& m : e.m) star |= (int)m.f.size() == e.r && std::all_of(m.f.begin(), m.f.end(), [](int f) { return f == 0; });
            if (!star) eq.push_back(i);
        }
        int pauto = mode == 0 ? 2 : 4;
        for (int i = 0; i < (int)tab.t.size(); ++i)
            if (tab.t[i].order > pauto && tab.t[i].order <= p) cl.push_back(i);
        if (pi) {
            int kp = q >= 8 ? 5 : 4;
            std::vector<char> bad(tab.t.size(), 0);
            for (size_t i = 0; i < tab.t.size(); ++i)
                for (auto& c : tab.t[i].ch) {
                    const Tree& u = tab.t[c.first];
                    if (bad[c.first] || (u.ch.size() == 1 && u.ch[0].second == 1 && u.ch[0].first == 0)) bad[i] = 1;
                }
            for (int i = 0; i < (int)tab.t.size(); ++i)
                if (tab.t[i].order <= kp && !(mode == 0 && bad[i])) pit.push_back(i);
        }
        need.assign(tab.t.size(), 0), needA.assign(tab.t.size(), 0);
        for (int e : eq)
            for (auto& m : tab.e[e].m)
                for (int f : m.f) need[f] = 1;
        for (int c : cl) need[c] = 1;
        for (int c : pit) need[c] = 1;
        nt = 0;
        for (int i = (int)tab.t.size() - 1; i >= 0; --i)
            if (need[i]) {
                nt = std::max(nt, i + 1);
                for (auto& c : tab.t[i].ch) need[c.first] = 1, needA[c.first] = 1;
            }
    }
};

struct RWork {
    int piv[SMAX], pv2[SMAX];
    Dual theta;
    Dual A[SMAX][SMAX], b[SMAX], c[SMAX];
    std::vector<Dual> ph, Ap, u, out;
    std::vector<REAL> r, J;
    int m = 0;
};

// theta -> (A,b);  returns false on a singular Vandermonde system / b_s = 0
static bool build(const Red& R, const REAL* th, RWork& W, bool jac) {
    const int s = R.s;
    int k = 0;
    auto var = [&]() {
        Dual d(th[k]);
        if (jac) dgrow(d, R.n), d.g[k] = 1;
        ++k;
        return d;
    };
    const Dual O(1.0), H(0.5);
    W.c[0] = Dual(0.0);
    for (int i = 1; i < s - 1; ++i)
        if (!(R.th0 && i == 2) && !(R.mode == 2 && i == 1)) W.c[i] = var();
    if (R.th0) W.c[2] = Dual(rat(2, 3)) * W.c[3];
    if (R.mode == 2) W.c[1] = Dual(rat(2, 3)) * W.c[2];
    const Dual c2 = W.c[1];
    W.c[s - 1] = R.mode == 0 ? O - H * c2 : O;
    Dual beta = R.mode == 0 ? H / (O - c2) : H;
    auto P = [&](const Dual& x) { return R.mode == 0 ? beta * x * (x - c2) : H * x * x; };
    auto omdP = [&](const Dual& x) { return R.mode == 0 ? O - beta * (Dual(2.0) * x - c2) : O - x; };
    for (int i = 0; i < s; ++i)
        for (int j = 0; j < s; ++j) W.A[i][j] = Dual(0.0);
    W.A[1][0] = c2;
    if (R.ker) {  // theta from stage 4:  c3 c4^2 / 2 = P2(c4)
        const Dual &c3 = W.c[2], &c4 = W.c[3];
        Dual den = (c4 - O) * (Dual(2.0) * c4 - O);
        if (Abs(den.v) < REAL(1e-12)) return false;
        W.theta = R.th0 ? Dual(0.0) : c4 * (H * c3 - Dual(rat(1, 3)) * c4) / den;
    }
    auto P2 = [&](const Dual& x) { return x * (x * x * Dual(rat(1, 3)) + W.theta * (x - O) * (Dual(2.0) * x - O)); };
    for (int i = 2; i < s - 1; ++i) {
        auto co = R.cols(i);
        const bool k3 = R.ker && i >= 4;
        const int pv = W.piv[i], pw = k3 ? W.pv2[i] : -1;
        Dual s0 = W.c[i], s1 = P(W.c[i]), s2 = k3 ? P2(W.c[i]) : Dual(0.0);
        for (int j : co) {
            if (j == 0 || j == pv || j == pw) continue;
            Dual a = var();
            W.A[i][j] = a;
            s0 -= a;
            Dual ac = a * W.c[j];
            s1 -= ac;
            if (k3) s2 -= ac * W.c[j];
        }
        if (W.c[pv].v == 0) return false;
        if (k3) {  // a_p c_p + a_r c_r = s1,  a_p c_p^2 + a_r c_r^2 = s2
            const Dual &x = W.c[pv], &y = W.c[pw];
            Dual dy = y - x;
            if (y.v == 0 || Abs(dy.v) < REAL(1e-12)) return false;
            W.A[i][pw] = (s2 - s1 * x) / (y * dy);
            W.A[i][pv] = (s1 * y - s2) / (x * dy);
            W.A[i][0] = s0 - W.A[i][pv] - W.A[i][pw];
        } else {
            W.A[i][pv] = s1 / W.c[pv];
            W.A[i][0] = s0 - W.A[i][pv];
        }
    }
    for (int i = 0; i < s; ++i) W.b[i] = Dual(0.0);
    for (int i : R.fre) W.b[i] = var();
    const int ns = (int)R.sol.size();
    std::vector<std::vector<Dual>> M(ns, std::vector<Dual>(ns + 1));
    std::vector<Dual> pw(s, O);
    for (int e = 0; e < ns; ++e) {
        M[e][ns] = Dual(rat(1, e + 1));
        for (int i : R.fre) M[e][ns] -= W.b[i] * pw[i];
        for (int j = 0; j < ns; ++j) M[e][j] = pw[R.sol[j]];
        for (int i : R.bs) pw[i] = pw[i] * W.c[i];
    }
    for (int a = 0; a < ns; ++a) {
        int pr = a;
        for (int i = a + 1; i < ns; ++i)
            if (Abs(M[i][a].v) > Abs(M[pr][a].v)) pr = i;
        if (Abs(M[pr][a].v) < REAL(1e-13)) return false;
        std::swap(M[a], M[pr]);
        for (int i = a + 1; i < ns; ++i) {
            if (M[i][a].v == 0 && M[i][a].n == 0) continue;
            Dual f = M[i][a] / M[a][a];
            for (int j = a + 1; j <= ns; ++j) M[i][j] -= f * M[a][j];
        }
    }
    for (int a = ns - 1; a >= 0; --a) {
        Dual z = M[a][ns];
        for (int j = a + 1; j < ns; ++j) z -= M[a][j] * W.b[R.sol[j]];
        W.b[R.sol[a]] = z / M[a][a];
    }
    if (Abs(W.b[s - 1].v) < REAL(1e-9)) return false;
    Dual ib = O / W.b[s - 1];
    for (int j = 0; j < s - 1; ++j) {
        if (R.mode == 2 && j == 1) continue;
        Dual z = W.b[j] * omdP(W.c[j]);
        for (int i = j + 1; i < s - 1; ++i) z -= W.b[i] * W.A[i][j];
        W.A[s - 1][j] = z * ib;
    }
    return true;
}

static REAL evalR(const Red& R, const REAL* th, RWork& W, bool jac) {
    if (!build(R, th, W, jac)) return 1e300;
    const int s = R.s;
    const Tables& T = *R.T;
    W.ph.resize((size_t)R.nt * s), W.Ap.resize((size_t)R.nt * s), W.u.resize(R.nt);
    W.out.clear();
    const Dual O(1.0);
    for (int t = 0; t < R.nt; ++t) {
        if (!R.need[t]) continue;
        Dual* f = &W.ph[(size_t)t * s];
        for (int i = 0; i < s; ++i) f[i] = O;
        for (auto& c : T.t[t].ch)
            for (int e = 0; e < c.second; ++e)
                for (int i = 0; i < s; ++i) f[i] = f[i] * W.Ap[(size_t)c.first * s + i];
        Dual z(0.0);
        for (int i : R.bs) z += W.b[i] * f[i];
        W.u[t] = z;
        if (R.needA[t])
            for (int i = 0; i < s; ++i) {
                Dual a(0.0);
                for (int j = 0; j < i; ++j)
                    if (!(R.mode == 2 && j == 1 && i >= 3)) a += W.A[i][j] * f[j];
                W.Ap[(size_t)t * s + i] = a;
            }
    }
    // left-over quadrature conditions
    std::vector<Dual> pw(s, O);
    double f = 1;
    for (int e = 1; e <= R.q; ++e) {
        f *= e;
        if (e > (int)R.sol.size()) {
            Dual z(-rat(1, e));
            for (int i : R.bs) z += W.b[i] * pw[i];
            W.out.push_back(z * Dual(R.word[e]));
        }
        for (int i : R.bs) pw[i] = pw[i] * W.c[i];
    }
    for (int t : R.cl) W.out.push_back((W.u[t] - Dual(REAL(1) / REAL(T.t[t].gamma))) * Dual(R.word[T.t[t].order]));
    for (int e : R.eq) {
        Dual acc(0.0);
        for (auto& m : T.e[e].m) {
            Dual pr(m.c);
            for (int g : m.f) pr = pr * W.u[g];
            acc += pr;
        }
        W.out.push_back(acc * Dual(T.e[e].scale * R.word[T.e[e].r]));
    }
    if (R.mode >= 1) {  // the defect stage (2 or 3) must be invisible to the dual vectors
        const int m = R.mode;
        std::vector<Dual> bc(s), bc2(s), bc3(s), Ac2(s), v1(s), v2(s), v3(s), mx(s);
        auto At = [&](const std::vector<Dual>& w, std::vector<Dual>& o) {
            for (int j = 0; j < s; ++j) {
                Dual z(0.0);
                for (int i = j + 1; i < s; ++i)
                    if (!(R.mode == 2 && j == 1 && i >= 3)) z += w[i] * W.A[i][j];
                o[j] = z;
            }
        };
        for (int i = 0; i < s; ++i) {
            bc[i] = W.b[i] * W.c[i], bc2[i] = bc[i] * W.c[i], bc3[i] = bc2[i] * W.c[i];
            Dual z(0.0);
            for (int j = 0; j < i; ++j) z += W.A[i][j] * W.c[j] * W.c[j];
            Ac2[i] = z;
        }
        At(bc, v1), At(bc2, v2), At(v1, v3);
        for (int i = 0; i < s; ++i) mx[i] = W.b[i] * Ac2[i] - Dual(2.0) * W.c[i] * v1[i];
        // dual vectors of order <= q+1-(order of the defect relation): 7 for (stage 2,q=7) and (stage 3,q=8), 3 for (stage 3,q=7)
        std::vector<std::vector<Dual>*> ws = {&bc, &bc2, &v1};
        if (R.q - R.mode >= 6) ws.insert(ws.end(), {&bc3, &mx, &v2, &v3});
        for (auto* w : ws) {
            Dual z(0.0);
            for (int i = m + 1; i < s; ++i) z += (*w)[i] * W.A[i][m];
            W.out.push_back(z);
        }
        if (m == 1) {
            Dual z(0.0);
            for (int i = 2; i < s; ++i) z += W.b[i] * W.A[i][1] * W.A[i][1];
            W.out.push_back(z);
        }
    }
    if (R.pi) {
        std::vector<Dual> y(s);
        for (int i = 0; i < s; ++i) {
            y[i] = Dual(th[R.n0 + i]);
            if (jac) dgrow(y[i], R.n), y[i].g[R.n0 + i] = 1;
        }
        for (int t : R.pit) {
            Dual z(0.0), pr(1.0);
            for (int i = 0; i < s; ++i) z += y[i] * W.ph[(size_t)t * s + i];
            for (auto& c : T.t[t].ch)
                for (int e = 0; e < c.second; ++e) pr = pr * W.u[c.first];
            W.out.push_back(z - pr);
        }
    }
    W.m = (int)W.out.size();
    W.r.resize(W.m);
    if (jac) W.J.assign((size_t)W.m * R.n, 0.0);
    REAL ss = 0;
    for (int i = 0; i < W.m; ++i) {
        W.r[i] = W.out[i].v;
        ss += W.r[i] * W.r[i];
        if (jac)
            for (int j = 0; j < W.out[i].n; ++j) W.J[(size_t)i * R.n + j] = W.out[i].g[j];
    }
    return ss;
}

static LMRes lmR(const Red& R, std::vector<REAL>& x, RWork& W, RWork& W2, const LMOpt& O) {
    const int n = R.n;
    REAL ss = evalR(R, x.data(), W, true);
    if (!(ss < 1e200)) return {1e300, 0, false};
    std::vector<REAL> d, Q, xn(n), D(n, 1.0);
    REAL jm = 0;
    for (int j = 0; j < n; ++j) {
        REAL z = 0;
        for (int i = 0; i < W.m; ++i) z += W.J[(size_t)i * n + j] * W.J[(size_t)i * n + j];
        jm = std::max(jm, z);
        D[j] = 1;
    }
    REAL mu = std::min<REAL>(O.mu0 * jm, 1e2), nu = 2, ref = ss;
    std::memcpy(W2.piv, W.piv, sizeof W.piv);
    std::memcpy(W2.pv2, W.pv2, sizeof W.pv2);
    int it = 0;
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
        for (int j = 0; j < n; ++j) xn[j] = x[j] + d[j], mx = std::max(mx, Abs(xn[j])), dn += d[j] * d[j];
        REAL sn = evalR(R, xn.data(), W2, false);
        REAL pr = 0;
        for (int i = 0; i < W.m; ++i) {
            REAL z = W.r[i];
            for (int j = 0; j < n; ++j) z += W.J[(size_t)i * n + j] * d[j];
            pr += z * z;
        }
        REAL pred = ss - pr, rho = (ss - sn) / (pred > 0 ? pred : 1e-300);
        if (Finite(sn) && sn < ss) {
            x = xn;
            if (mx > O.big) return {sn, it, false};
            ss = evalR(R, x.data(), W, true);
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

int main(int argc, char** argv) {
    int s = atoi(arg(argc, argv, "--s", "7").c_str()), p = atoi(arg(argc, argv, "--p", "2").c_str()), q = atoi(arg(argc, argv, "--q", "7").c_str());
    std::string mode = arg(argc, argv, "--mode", "def"), out = arg(argc, argv, "--out", "");
    long starts = atol(arg(argc, argv, "--starts", "100000000").c_str()), seed = atol(arg(argc, argv, "--seed", "1").c_str());
    int threads = atoi(arg(argc, argv, "--threads", "8").c_str()), maxit = atoi(arg(argc, argv, "--maxit", "400").c_str());
    int pi = atoi(arg(argc, argv, "--pi", q >= 8 ? "1" : "0").c_str()), verbose = atoi(arg(argc, argv, "--v", "1").c_str());
    double tmax = atof(arg(argc, argv, "--tmax", "30").c_str()), sig = atof(arg(argc, argv, "--sig", "0.4").c_str());
    int maxsol = atoi(arg(argc, argv, "--maxsol", "1000000").c_str());
    double wexp = atof(arg(argc, argv, "--wexp", "0.5").c_str()), big = atof(arg(argc, argv, "--big", "40").c_str());
    double stallfac = atof(arg(argc, argv, "--stallfac", "0.7").c_str());
    Tables T;
    if (!T.load(arg(argc, argv, "--tables", "D:/pep-rk-arena/solvers/algebra/tables.txt"))) return 2;
    Red R;
    R.ker = mode == "ker";
    R.th0 = R.ker && atoi(arg(argc, argv, "--theta0", "0").c_str());
    R.init(T, s, p, q, mode == "def" ? 0 : mode == "cls" ? 1 : 2, pi != 0, wexp);
    Problem F;
    F.init(T, s, p, q);
    F.finalize();
    LMOpt O;
    O.maxit = maxit, O.tol = 1e-25, O.big = big, O.stallfac = stallfac;
    auto t0 = std::chrono::steady_clock::now();
    auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    long done = 0, found = 0, its = 0, next = 0;
    std::vector<double> fin;
    int dump = atoi(arg(argc, argv, "--dump", "0").c_str());  // print the best unconverged end points
    std::vector<std::pair<double, std::vector<double>>> nearp;
    FILE* fo = out.empty() ? nullptr : fopen(out.c_str(), "a");
    omp_set_num_threads(threads);
    int mrows = 0;
#pragma omp parallel
    {
        auto W = std::make_unique<RWork>(), W2 = std::make_unique<RWork>();
        Work V;
        for (;;) {
            long k;
#pragma omp critical
            k = (el() > tmax || found >= maxsol || next >= starts) ? -1 : next++;
            if (k < 0) break;
            std::mt19937_64 rng(seed * 1000003ULL + k);
            std::normal_distribution<double> N(0, 1);
            std::uniform_real_distribution<double> U(0, 1);
            std::vector<REAL> x(R.n, 0.0);
            std::vector<double> c(s - 2);
            for (auto& v : c) v = 0.02 + 0.96 * U(rng);
            if (U(rng) < 0.7) std::sort(c.begin(), c.end());
            if (U(rng) < 0.7) c[0] = 0.02 + 0.3 * U(rng);
            if (R.th0) c[1] = 2 * c[2] / 3;
            if (R.mode == 2) c[0] = 2 * c[1] / 3;
            int kk = 0;
            for (int i = 0; i < s - 2; ++i)
                if (!(R.th0 && i == 1) && !(R.mode == 2 && i == 0)) x[kk++] = c[i];
            double sg = sig * std::pow(3.0, 2 * U(rng) - 1);
            W->piv[1] = 0;
            for (int i = 2; i < s - 1; ++i) {
                auto co = R.cols(i);
                int pv = -1;
                for (int j : co)
                    if (j && (pv < 0 || std::fabs(c[j - 1]) > std::fabs(c[pv - 1]))) pv = j;
                int pw = -1;
                if (R.ker && i >= 4) {  // best conditioned pivot pair
                    double bestd = -1;
                    for (int a : co)
                        for (int e : co)
                            if (a && e > a) {
                                double dd = std::fabs(c[a - 1] * c[e - 1] * (c[e - 1] - c[a - 1]));
                                if (dd > bestd) bestd = dd, pv = a, pw = e;
                            }
                }
                W->piv[i] = pv, W->pv2[i] = pw;
                for (int j : co)
                    if (j && j != pv && j != pw) x[kk++] = c[i - 1] / i + sg * N(rng);
            }
            for (size_t e = 0; e < R.fre.size(); ++e) x[kk++] = 1.0 / s + 0.3 * sg * N(rng);
            if (R.pi) {
                for (int i = 0; i < s; ++i) x[R.n0 + i] = 0;
                if (evalR(R, x.data(), *W, true) < 1e200) {
                    std::vector<REAL> Jy((size_t)W->m * s), d, Q, D(s, 1.0);
                    for (int i = 0; i < W->m; ++i)
                        for (int j = 0; j < s; ++j) Jy[(size_t)i * s + j] = W->J[(size_t)i * R.n + R.n0 + j];
                    if (lm_step(Jy, W->r, W->m, s, 1e-6, D, d, Q))
                        for (int j = 0; j < s; ++j) x[R.n0 + j] = d[j];
                }
            }
            LMRes L = lmR(R, x, *W, *W2, O);
            bool ok = L.ok;
            double fs = 1e300, mx = 0;
            std::vector<REAL> z(F.nvar(), 0.0);
            if (ok) {
                build(R, x.data(), *W, false);
                for (int i = 1; i < s; ++i)
                    for (int j = 0; j < i; ++j) z[Problem::aidx(i, j)] = W->A[i][j].v;
                for (int i = 0; i < s; ++i) z[F.nA() + i] = W->b[i].v;
                fs = (double)evaluate(F, z.data(), V, false);
                for (REAL v : z) mx = std::max(mx, (double)Abs(v));
                ok = fs < 1e-19;
            }
#pragma omp critical
            {
                ++done;
                its += L.it;
                mrows = std::max(mrows, W->m);
                fin.push_back((double)L.ss);
                if (dump && !ok && L.ss < 1e-8 && build(R, x.data(), *W, false)) {
                    std::vector<double> v;
                    double mxx = 0;
                    for (int i = 0; i < s; ++i) v.push_back((double)W->c[i].v);
                    for (int i = 0; i < s; ++i) v.push_back((double)W->b[i].v);
                    for (int i = 0; i < s; ++i)
                        for (int j = 0; j < i; ++j) mxx = std::max(mxx, std::fabs((double)W->A[i][j].v));
                    v.push_back(mxx), v.push_back((double)W->theta.v), v.push_back(L.it);
                    nearp.push_back({(double)L.ss, v});
                }
                if (ok) {
                    ++found;
                    evalR(R, x.data(), *W, true);
                    auto sv = singvals(W->J, W->m, R.n);
                    int nul = R.n - numrank(sv, 1e-8);
                    if (verbose) {
                        printf("[%6.1fs] #%ld start %ld it=%d |r_full|=%.1e max=%.3f family_dim=%d\n   c:", el(), found, k, L.it, std::sqrt(fs), mx, nul);
                        for (int i = 0; i < s; ++i) printf(" %.5f", (double)W->c[i].v);
                        printf("\n   b:");
                        for (int i = 0; i < s; ++i) printf(" %.5f", (double)W->b[i].v);
                        printf("\n");
                        fflush(stdout);
                    }
                    if (fo) {
                        fprintf(fo, "{\"s\":%d,\"p\":%d,\"q\":%d,\"struct\":\"reduced-%s\",\"max\":%.6g,\"res\":%.3e,\"nullity\":%d,\"x\":[", s, p, q, mode.c_str(), mx, std::sqrt(fs), nul);
                        for (size_t i = 0; i < z.size(); ++i) fprintf(fo, "%s%s", i ? "," : "", rstr(z[i]).c_str());
                        fprintf(fo, "]}\n");
                        fflush(fo);
                    }
                }
            }
        }
    }
    std::sort(fin.begin(), fin.end());
    printf("reduced-%s PEP(%d,%d,%d): %d unknowns (%d geometric + %d y), %d residuals; %ld starts, %ld hits, %.1fs, %.1f starts/s, mean it %.0f; best |r|=%.2e",
           mode.c_str(), s, p, q, R.n, R.n0, R.n - R.n0, mrows, done, found, el(), done / el(), (double)its / std::max(1L, done), fin.empty() ? 0.0 : std::sqrt(fin[0]));
    for (double z : {0.01, 0.1, 0.5})
        if (!fin.empty()) printf(" q%.0f%%=%.1e", 100 * z, std::sqrt(fin[(size_t)(z * (fin.size() - 1))]));
    printf("\n");
    std::sort(nearp.begin(), nearp.end());
    for (int i = 0; i < std::min<int>(dump, nearp.size()); ++i) {
        auto& v = nearp[i].second;
        printf("  near |r|=%.2e it=%.0f max|a|=%.3g theta=%.5f\n    c:", std::sqrt(nearp[i].first), v[2 * s + 2], v[2 * s], v[2 * s + 1]);
        for (int j = 0; j < s; ++j) printf(" %.5f", v[j]);
        printf("\n    b:");
        for (int j = 0; j < s; ++j) printf(" %.5f", v[s + j]);
        printf("\n");
    }
    if (fo) fclose(fo);
}
