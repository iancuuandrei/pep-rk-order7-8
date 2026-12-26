// explore.cpp -- annealing ON positive-dimensional PEP solution families.
//   explore --in sols.jsonl --struct c2+b2+d1+ai2+b3+pi5 --time 60 --threads 12 --out best.jsonl
//
// The regularised structured systems (Theorem 3) have constant-rank Jacobians along the family, so
// a tangent step  t = v - J^+ J v  followed by 2-4 Gauss-Newton corrections stays on the variety.
// Objective = arena composite fitness (4 I/s - 2.5 log10 max(1,maxc) - .8 log10 e_pep - .4 log10 e_cl)
// with an optional extra weight on I_stab and a guidance term when the leading imaginary-axis
// coefficient has the wrong sign.
#include <omp.h>

#include <chrono>
#include <complex>

#include "pep_engine.hpp"
#include "structures.hpp"
using namespace pep;

static std::string arg(int argc, char** argv, const char* k, const char* d) {
    for (int i = 1; i + 1 < argc; ++i)
        if (!std::strcmp(argv[i], k)) return argv[i + 1];
    return d;
}
static std::string field(const std::string& l, const std::string& key) {
    auto p = l.find("\"" + key + "\":");
    if (p == std::string::npos) return "";
    p += key.size() + 3;
    while (p < l.size() && l[p] == ' ') ++p;
    if (l[p] == '"') return l.substr(p + 1, l.find('"', p + 1) - p - 1);
    if (l[p] == '[') return l.substr(p + 1, l.find(']', p) - p - 1);
    return l.substr(p, l.find_first_of(",}", p) - p);
}

struct Stab {
    double I = 0, lead = 0;
};
// imaginary axis: |R(iy)|^2-1 = sum d_m x^m, x=y^2;  the first m0 = floor(q/2)+1 -1 coefficients vanish by PEP order q
static Stab istab(const Method& M, int q) {
    int s = M.s;
    double a[SMAX + 1], v[SMAX], w[SMAX];
    a[0] = 1;
    for (int i = 0; i < s; ++i) v[i] = 1;
    for (int k = 1; k <= s; ++k) {
        double z = 0;
        for (int i = 0; i < s; ++i) z += M.b[i] * v[i];
        a[k] = z;
        for (int i = 0; i < s; ++i) {
            w[i] = 0;
            for (int j = 0; j < i; ++j) w[i] += M.A[i][j] * v[j];
        }
        for (int i = 0; i < s; ++i) v[i] = w[i];
    }
    double d[SMAX + 1];
    for (int m = 1; m <= s; ++m) {
        double acc = 0;
        for (int j = std::max(0, 2 * m - s); j <= std::min(s, 2 * m); ++j) {
            int k = 2 * m - j;
            acc += (((j - k) / 2) % 2 == 0 ? 1.0 : -1.0) * a[j] * a[k];
        }
        d[m] = acc;
    }
    int m0 = q / 2 + 1;  // y^{2m}, 2m <= q vanish
    Stab S;
    if (m0 > s) return S;
    S.lead = d[m0];
    if (d[m0] >= -1e-12) return S;
    auto Q = [&](double x) {
        double z = 0;
        for (int m = s; m >= m0; --m) z = z * x + d[m];
        return z;
    };
    double lo = 0, x = 0;
    const double ymax = 2.0 * s, h = ymax / 1200;
    for (double y = h; y <= ymax; y += h) {
        if (Q(y * y) > 0) {
            double a0 = lo, b0 = y;
            for (int it = 0; it < 50; ++it) {
                double c = 0.5 * (a0 + b0);
                (Q(c * c) > 0 ? b0 : a0) = c;
            }
            S.I = a0;
            return S;
        }
        lo = y;
    }
    (void)x;
    S.I = ymax;
    return S;
}

int main(int argc, char** argv) {
    std::string in = arg(argc, argv, "--in", ""), out = arg(argc, argv, "--out", ""), st = arg(argc, argv, "--struct", "none");
    int threads = atoi(arg(argc, argv, "--threads", "12").c_str());
    double tmax = atof(arg(argc, argv, "--time", "60").c_str());
    double T0 = atof(arg(argc, argv, "--temp", "0.08").c_str());
    double step0 = atof(arg(argc, argv, "--step", "0.03").c_str());
    double wI = atof(arg(argc, argv, "--wI", "4").c_str()), wC = atof(arg(argc, argv, "--wC", "2.5").c_str());
    double wE = atof(arg(argc, argv, "--wE", "0.8").c_str()), wK = atof(arg(argc, argv, "--wK", "0.4").c_str());
    double maxres = atof(arg(argc, argv, "--maxres", "1e-10").c_str()), maxc0 = atof(arg(argc, argv, "--maxc", "12").c_str());
    long seed = atol(arg(argc, argv, "--seed", "1").c_str());
    int keep = atoi(arg(argc, argv, "--keep", "12").c_str());
    int pov = atoi(arg(argc, argv, "--p", "0").c_str());
    double wexp = atof(arg(argc, argv, "--wexp", "0.5").c_str());
    double cpen = atof(arg(argc, argv, "--cpen", "1").c_str());  // penalty for nodes outside [0,1]
    int elim = atoi(arg(argc, argv, "--elim", "0").c_str());      // 1: stage elimination walk, minimise |b_{s-1}|
    double ecap = atof(arg(argc, argv, "--ecap", "20").c_str());   // coefficient cap of the elimination walk
    Tables T;
    if (!T.load(arg(argc, argv, "--tables", "D:/pep-rk-arena/solvers/algebra/tables.txt"))) return 2;
    std::ifstream fi(in);
    std::string l;
    std::vector<std::string> L;
    while (std::getline(fi, l))
        if (l.size() > 10 && atof(field(l, "res").c_str()) <= maxres && atof(field(l, "max").c_str()) <= maxc0) L.push_back(l);
    if (L.empty()) {
        printf("no input solutions\n");
        return 1;
    }
    const int s = atoi(field(L[0], "s").c_str()), q = atoi(field(L[0], "q").c_str());
    const int p = pov ? pov : atoi(field(L[0], "p").c_str());
    struct Best {
        double f;
        std::vector<REAL> x;
        double I, mc, ep, ec;
    };
    std::vector<Best> pool;
    auto t0 = std::chrono::steady_clock::now();
    auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    omp_set_num_threads(threads);
    long nprop = 0, nacc = 0, nfail = 0;
#pragma omp parallel reduction(+ : nprop, nacc, nfail)
    {
        int id = omp_get_thread_num();
        std::mt19937_64 rng(seed * 10007 + id);
        std::normal_distribution<double> N(0, 1);
        std::uniform_real_distribution<double> U(0, 1);
        Problem P, F, Ep, Ec;
        P.init(T, s, p, q);
        apply_structure(P, st);
        P.set_weights(wexp);
        P.finalize();
        F.init(T, s, p, q);
        F.finalize();
        // error functionals: PEP order q+1 (if tabulated) and classical order p+1
        Ep.init(T, s, 1, q);
        Ep.eqs.clear();
        Ep.cls.clear();
        for (int i = 0; i < (int)T.e.size(); ++i)
            if (T.e[i].r == q + 1) Ep.eqs.push_back(i);
        bool haveE = !Ep.eqs.empty();
        if (haveE) Ep.finalize();
        Ec.init(T, s, 1, 1);
        Ec.cls.clear();
        for (int i = 0; i < (int)T.t.size(); ++i)
            if (T.t[i].order == p + 1) Ec.cls.push_back(i);
        Ec.finalize();
        Work W, V;
        auto fitness = [&](const std::vector<REAL>& x, Best& B) {
            Method M;
            unpack(F, x.data(), M);
            Stab S = istab(M, q);
            double mc = 0, cp = 0;
            for (int i = 0; i < F.nvar(); ++i) mc = std::max(mc, std::fabs(x[i]));
            for (int i = 0; i < s; ++i) {
                double c = 0;
                for (int j = 0; j < i; ++j) c += M.A[i][j];
                cp += std::max(0.0, -c) + std::max(0.0, c - 1);
            }
            double ep = haveE ? std::sqrt(evaluate(Ep, x.data(), V, false)) : 1.0;
            double ec = std::sqrt(evaluate(Ec, x.data(), V, false));
            double f = wI * std::min(S.I / s, 1.0) - wC * std::log10(std::max(mc, 1.0)) - wE * std::log10(std::max(ep, 1e-16)) - wK * std::log10(std::max(ec, 1e-16)) - cpen * cp;
            f -= 0.15 * std::log10(1 + mc);
            if (S.I == 0) f -= std::min(1.0, 0.3 + std::max(0.0, S.lead) * 1e4);
            if (elim) {  // D(1): b_{s-1}=0 => a_{s,s-1}=0, i.e. an (s-1)-stage method
                f = -std::log10(std::fabs(M.b[s - 2]) + 1e-16) - 3 * std::max(0.0, std::log10(mc / ecap));
                ep = M.b[s - 2];
            }
            B = {f, x, S.I / s, mc, ep, ec};
            return f;
        };
        int run = 0;
        while (el() < tmax) {
            const std::string& ln = L[(id + run++ * threads + (int)(U(rng) * L.size())) % L.size()];
            std::vector<REAL> x;
            std::stringstream sx(field(ln, "x"));
            std::string tk;
            while (std::getline(sx, tk, ',')) {
                tk.erase(std::remove(tk.begin(), tk.end(), '"'), tk.end());
                x.push_back(parse(tk));
            }
            x.resize(F.nvar());
            while ((int)x.size() < P.nvar()) x.push_back(0.3 * N(rng));
            fit_extras(P, x, W, 3, 1e-14);
            LMOpt O;
            O.maxit = 40;
            O.tol = 1e-26;
            O.mu0 = 1e-12;
            O.big = 1e4;
            O.stall = 1000;
            LMRes R = lm(P, x, W, O);
            if (!(R.ss < 1e-22)) {
                ++nfail;
                continue;
            }
            Best cur, best;
            double fc = fitness(x, cur);
            best = cur;
            double step = step0;
            const double span = std::min(tmax - el(), std::max(8.0, tmax / 4));
            const double ts = el();
            std::vector<REAL> d, Q, D(P.nvar(), 1.0), rhs, xn;
            long localp = 0, locala = 0;
            evaluate(P, x.data(), W, true);
            while (el() - ts < span) {
                double fr = (el() - ts) / span, Tm = T0 * std::pow(0.02, fr);
                // tangent direction
                std::vector<REAL> v(P.nvar());
                for (int i = 0; i < P.nvar(); ++i) v[i] = i < F.nvar() ? N(rng) : 0.0;
                rhs.assign(W.m, 0.0);
                for (int i = 0; i < W.m; ++i)
                    for (int j = 0; j < W.n; ++j) rhs[i] += W.J[(size_t)i * W.n + j] * v[j];
                if (!lm_step(W.J, rhs, W.m, W.n, 1e-13, D, d, Q)) break;
                double nn = 0;
                for (int i = 0; i < P.nvar(); ++i) v[i] += d[i];  // lm_step solves J d = -rhs
                for (int i = 0; i < F.nvar(); ++i) nn += v[i] * v[i];
                nn = std::sqrt(nn / F.nvar());
                if (!(nn > 0)) break;
                double h = step * std::exp(0.7 * N(rng));
                xn = x;
                for (int i = 0; i < P.nvar(); ++i) xn[i] += h * v[i] / nn;
                Work W2;
                LMOpt O2;
                O2.maxit = 9;
                O2.tol = 1e-26;
                O2.mu0 = 1e-13;
                O2.big = 1e4;
                O2.stall = 1000;
                LMRes R2 = lm(P, xn, W2, O2);
                ++nprop, ++localp;
                bool acc = false;
                if (R2.ss < 1e-23) {
                    Best cand;
                    double fn = fitness(xn, cand);
                    if (std::isfinite(fn) && (fn > fc || U(rng) < std::exp((fn - fc) / Tm))) {
                        double fs = evaluate(F, xn.data(), V, false);
                        if (fs < 1e-22) {
                            acc = true;
                            x = xn;
                            fc = fn;
                            evaluate(P, x.data(), W, true);
                            if (fn > best.f) best = cand;
                        }
                    }
                }
                if (acc) ++nacc, ++locala, step = std::min(step * 1.12, 0.5);
                else step = std::max(step * 0.955, 1e-6);
            }
#pragma omp critical
            {
                bool dup = false;
                for (auto& B : pool) {
                    double m = 0;
                    for (int i = 0; i < F.nvar(); ++i) m = std::max(m, std::fabs(B.x[i] - best.x[i]));
                    if (m < 1e-2) {
                        dup = true;
                        if (best.f > B.f) B = best;
                    }
                }
                if (!dup) pool.push_back(best);
            }
        }
    }
    std::sort(pool.begin(), pool.end(), [](auto& a, auto& b) { return a.f > b.f; });
    printf("PEP(%d,%d,%d) %s: %zu inputs, %ld proposals, %ld accepted, %ld failed starts, %zu results\n", s, p, q, st.c_str(), L.size(), nprop, nacc, nfail, pool.size());
    FILE* fo = out.empty() ? nullptr : fopen(out.c_str(), "a");
    Problem F;
    F.init(T, s, p, q);
    for (int k = 0; k < std::min<int>(keep, (int)pool.size()); ++k) {
        auto& B = pool[k];
        printf("  f=%.3f I/s=%.4f max=%.3f e_pep=%.2e e_cl=%.2e\n", B.f, B.I, B.mc, B.ep, B.ec);
        if (fo) {
            fprintf(fo, "{\"s\":%d,\"p\":%d,\"q\":%d,\"struct\":\"%s\",\"max\":%.6g,\"res\":1e-12,\"nullity\":-1,\"I\":%.6f,\"f\":%.4f,\"x\":[", s, p, q, st.c_str(), B.mc, B.I, B.f);
            for (size_t i = 0; i < B.x.size(); ++i) fprintf(fo, "%s%.17g", i ? "," : "", B.x[i]);
            fprintf(fo, "]}\n");
        }
    }
    if (fo) fclose(fo);
}
