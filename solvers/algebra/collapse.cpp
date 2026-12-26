// collapse.cpp -- exact collapse counts of the PEP(s,p,q) system under simplifying assumptions.
//   collapse --s 8 --p 3 --q 7 --structs "c2+b2,d1,c2+b2+d1" [--K 0] [--threads 12] [--names 1]
//
// For every structure S (see structures.hpp) random points of the manifold
//        M_S = { (A,b) : sum b = 1, S holds }
// are computed in quad precision.  On these points all equations of the plain system
// (classical conditions of order 2..p, E(T) of order p+1..q) are evaluated and we report
//   codim    codimension of M_S inside {sum b = 1}      (numerical rank, two samples)
//   zero     number of equations vanishing identically on M_S
//   lin      dimension of the linear span of the surviving equations as functions on M_S
//   jac      rank of the differentials of the equations on the tangent space of M_S (generic point)
//   net      (#equations - lin) - codim :  net gain in degrees of freedom of the assumption
//   dim-lin  dim M_S - lin : naive dimension count for solutions inside M_S
#define PEP_QUAD
#include <omp.h>

#include <chrono>

#include "pep_engine.hpp"
#include "structures.hpp"
using namespace pep;

static std::string arg(int argc, char** argv, const char* k, const char* d) {
    for (int i = 1; i + 1 < argc; ++i)
        if (!std::strcmp(argv[i], k)) return argv[i + 1];
    return d;
}

static int qrank(std::vector<REAL> sv, double tol, double& gap) {
    int r = 0;
    for (REAL v : sv) r += v > REAL(tol) * sv[0];
    gap = r < (int)sv.size() && r > 0 ? (double)(sv[r - 1] / std::max<REAL>(sv[r], REAL(1e-40))) : 1e40;
    return r;
}

int main(int argc, char** argv) {
    int s = atoi(arg(argc, argv, "--s", "8").c_str()), p = atoi(arg(argc, argv, "--p", "3").c_str());
    int q = atoi(arg(argc, argv, "--q", "7").c_str());
    std::string list = arg(argc, argv, "--structs", "none");
    int K = atoi(arg(argc, argv, "--K", "0").c_str()), threads = atoi(arg(argc, argv, "--threads", "12").c_str());
    long seed = atol(arg(argc, argv, "--seed", "1").c_str());
    int names = atoi(arg(argc, argv, "--names", "0").c_str());
    double cmin = atof(arg(argc, argv, "--cmin", "1e-2").c_str());
    double c2fix = atof(arg(argc, argv, "--c2", "0.3").c_str());  // c_2 is frozen (0: free)
    std::string tab = arg(argc, argv, "--tables", "D:/pep-rk-arena/solvers/algebra/tables.txt");
    Tables T;
    if (!T.load(tab)) return 2;
    omp_set_num_threads(threads);
    Problem F;
    F.init(T, s, p, q);
    F.cls.erase(F.cls.begin());  // drop sum b = 1
    F.finalize();
    const int nE = (int)(F.cls.size() + F.eqs.size());
    if (!K) K = nE + 40;
    printf("PEP(%d,%d,%d): %d unknowns, %d equations beyond sum b=1\n", s, p, q, F.nvar(), nE);
    printf("%-26s %5s %5s | %5s %5s %5s | %5s %7s | distinct active nodes (min over samples)\n", "structure", "codim", "dim", "zero", "lin", "jac", "net", "dim-lin");
    std::stringstream ss(list);
    std::string st;
    while (std::getline(ss, st, ',')) {
        Problem P;
        P.init(T, s, 1, 1);
        if (!apply_structure(P, st)) {
            printf("%-26s unknown token\n", st.c_str());
            continue;
        }
        if (c2fix != 0) {  // reduction coefficients may depend on c_2: count generators at frozen c_2
            auto base = P.cons;
            P.cons = [base, c2fix](Ctx& C, std::vector<Dual>& out) {
                if (base) base(C, out);
                out.push_back(C.c[1] - Dual(REAL(c2fix)));
            };
        }
        P.finalize();
        std::vector<std::vector<REAL>> pts;
        long tries = 0;
        auto t0 = std::chrono::steady_clock::now();
        auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
#pragma omp parallel
        {
            Work W;
            LMOpt O;
            O.maxit = 300;
            O.tol = 1e-58;
            O.big = 12;
            O.stall = 60;
            O.stallfac = 0.5;
            for (;;) {
                long k;
#pragma omp critical
                k = (int)pts.size() >= K || el() > 120 ? -1 : tries++;
                if (k < 0) break;
                std::mt19937_64 rng(seed * 7919 + k);
                std::vector<REAL> x;
                init_point(P, st, rng, 0.45, x);
                fit_extras(P, x, W, 2, 1e-3);
                LMRes R = lm(P, x, W, O);
                if (!(R.ss < REAL(1e-54))) continue;
                // non-degeneracy: |c_2| bounded away from 0, moderate size
                double c2 = (double)Abs(x[0]);
                if (c2 < cmin) continue;
#pragma omp critical
                if ((int)pts.size() < K) pts.push_back(x);
            }
        }
        if ((int)pts.size() < std::min(K, 20)) {
            printf("%-26s only %zu admissible samples in %ld tries (empty or degenerate manifold)\n", st.c_str(), pts.size(), tries);
            continue;
        }
        // codimension: rank of the structural Jacobian (extras eliminated) at a few points -> take the minimum nullity
        int dim = 1 << 30, jac = 0;
        double gmin = 1e40;
        int nodes = s;
        const int nv = F.nvar();
#pragma omp parallel for schedule(dynamic, 1)
        for (int k = 0; k < std::min<int>(8, (int)pts.size()); ++k) {
            Work W, V;
            evaluate(P, pts[k].data(), W, true);
            auto sv = singvals(W.J, W.m, W.n);
            double g;
            int r = qrank(sv, 1e-14, g);
            // tangent space: null space of W.J -> projector via QR on augmented system; use jac = rank[W;V] - rank W
            evaluate(F, pts[k].data(), V, true);
            std::vector<REAL> J((size_t)(W.m + V.m) * W.n, 0.0);
            // scale rows to unit norm to make the rank decision robust
            auto put = [&](const std::vector<REAL>& S, int m, int n, int off) {
                for (int i = 0; i < m; ++i) {
                    REAL z = 0;
                    for (int j = 0; j < n; ++j) z += S[(size_t)i * n + j] * S[(size_t)i * n + j];
                    z = z > 0 ? 1 / Sqrt(z) : REAL(0);
                    for (int j = 0; j < n; ++j) J[(size_t)(off + i) * W.n + j] = S[(size_t)i * n + j] * z;
                }
            };
            put(W.J, W.m, W.n, 0);
            put(V.J, V.m, V.n, W.m);
            auto sv2 = singvals(J, W.m + V.m, W.n);
            double g2;
            int r2 = qrank(sv2, 1e-14, g2);
#pragma omp critical
            {
                dim = std::min(dim, W.n - r);
                jac = std::max(jac, r2 - r);
                gmin = std::min(gmin, std::min(g, g2));
            }
        }
        // node statistics
        for (auto& x : pts) {
            std::vector<double> c;
            for (int i = 0; i < s; ++i) {
                REAL z = 0;
                for (int j = 0; j < i; ++j) z += x[Problem::aidx(i, j)];
                if ((double)Abs(x[F.nA() + i]) > 1e-10) c.push_back((double)z);
            }
            std::sort(c.begin(), c.end());
            int nd = c.empty() ? 0 : 1;
            for (size_t i = 1; i < c.size(); ++i) nd += c[i] - c[i - 1] > 1e-9;
            nodes = std::min(nodes, nd);
        }
        // linear span of the equations on M_S
        const int M = (int)pts.size();
        std::vector<REAL> R((size_t)M * nE);
#pragma omp parallel
        {
            Work V;
#pragma omp for
            for (int k = 0; k < M; ++k) {
                evaluate(F, pts[k].data(), V, false);
                for (int e = 0; e < nE; ++e) R[(size_t)k * nE + e] = V.r[e];
            }
        }
        std::vector<int> keep;
        for (int e = 0; e < nE; ++e) {
            REAL m = 0;
            for (int k = 0; k < M; ++k) m = std::max(m, Abs(R[(size_t)k * nE + e]));
            if (m > REAL(1e-24)) keep.push_back(e);
        }
        std::vector<REAL> Q((size_t)M * keep.size());
        // row and column equilibration
        for (size_t e = 0; e < keep.size(); ++e) {
            REAL z = 0;
            for (int k = 0; k < M; ++k) z += R[(size_t)k * nE + keep[e]] * R[(size_t)k * nE + keep[e]];
            z = 1 / Sqrt(z);
            for (int k = 0; k < M; ++k) Q[(size_t)k * keep.size() + e] = R[(size_t)k * nE + keep[e]] * z;
        }
        double g3 = 1e40;
        int lin = 0;
        if (!keep.empty()) {
            auto sv = singvals(Q, M, (int)keep.size());
            lin = qrank(sv, 1e-15, g3);
        }
        if (c2fix != 0) dim += 1;  // give the frozen parameter back
        int codim = nv - 1 - dim;
        printf("%-26s %5d %5d | %5zu %5d %5d | %5d %7d | %d   (gaps %.0e %.0e, %d pts, %.0fs)\n", st.c_str(), codim, dim, nE - keep.size(), lin, jac,
               nE - lin - codim, dim - lin, nodes, gmin, g3, M, el());
        if (names) {
            printf("    surviving:");
            for (int e : keep) printf(" %s", e < (int)F.cls.size() ? ("order" + std::to_string(T.t[F.cls[e]].order)).c_str() : T.e[F.eqs[e - F.cls.size()]].name.c_str());
            printf("\n");
        }
        fflush(stdout);
    }
}
