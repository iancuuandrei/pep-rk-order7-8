// homot: continue the lowest non-converged minima (near_S_P_Q.txt) to exact solutions with the __float128 Newton homotopy.
//   homot_S_P_Q[_xT iI][_rR]  file threads maxlines pooldir [maxsteps]
#include <omp.h>
#include <unistd.h>

#include <ctime>
#include <fstream>
#include <sstream>

#include "pep_homotopy.hpp"
using namespace pep;
#ifndef PX
#define PX 0
#endif
#ifndef PI0
#define PI0 2
#endif
#ifndef PRM
#define PRM 0
#endif
constexpr int S = PS, P = PP, Q = PQ;
using HM = Homotopy<S, P, Q, PX, PI0, PRM>;
constexpr int NT = HM::NT, N = HM::N;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    const int th = atoi(argv[2]), maxl = atoi(argv[3]);
    const std::string pool = argv[4];
    const int maxsteps = argc > 5 ? atoi(argv[5]) : 900;
    std::vector<std::vector<double>> X;
    std::string line;
    while (int(X.size()) < maxl && std::getline(f, line)) {
        std::istringstream is(line);
        double c;
        is >> c;
        std::vector<double> x(N);
        bool ok = true;
        for (auto& v : x) ok &= bool(is >> v);
        if (ok) X.push_back(x);
    }
    char pn[300];
    const long tag = long(std::time(nullptr)) % 100000000L * 100 + long(getpid()) % 100;
    AsyncWriter w;
    std::snprintf(pn, sizeof pn, "%s/pool_%d_%d_%d.%ld.bin", pool.c_str(), S, P, Q, tag);
    const int fb = w.open(pn, "wb");
    std::snprintf(pn, sizeof pn, "%s/sol_%d_%d_%d.%ld.jsonl", pool.c_str(), S, P, Q, tag);
    const int fj = w.open(pn, "wb");
    w.start();
    int nsol = 0;
    std::vector<Vq> XE(X.size());
    std::vector<double> RE(X.size(), 1);
    const double T0 = omp_get_wtime();
#pragma omp parallel for num_threads(th) schedule(dynamic, 1)
    for (size_t k = 0; k < X.size(); k++) {
        auto H = std::make_unique<HM>();
        ErrNorm<S, P, Q> en;
        Vq x(X[k].begin(), X[k].end()), t(NT);
        HM::PM::fromx(x.data(), t.data());
        const bool ok = H->run(t, x, 1e-29, 15, maxsteps);
        XE[k] = x, RE[k] = H->res_ref;
        double xd[N], cs[S], gap = 1e9;
        for (int i = 0; i < N; i++) xd[i] = double(x[i]);
        for (int i = 0; i < S; i++) {
            cs[i] = 0;
            for (int j = 0; j < i; j++) cs[i] += xd[ia(i, j)];
            for (int j = 0; j < i; j++) gap = std::min(gap, std::fabs(cs[i] - cs[j]));
        }
        Record R;
        R.s = S, R.p = P, R.q = Q, R.x = x, R.res_max = H->res_ref, R.res_l2 = H->res_ref2;
        R.m = metrics<S, P, Q>(xd, &en);
        R.dim = H->rank_used > 0 ? NT - H->rank_used : -1;
#pragma omp critical
        {
            std::printf("%s line %2zu: rank %d/%d tail", ok ? "SOLUTION " : "         ", k, H->rank_used, NT);
            for (int q = 0; q < 8; q++) std::printf(" %.0e", H->tail[q]);
            std::printf(" | %d steps -> s=%.1e moved %.2e referee=%.1e maxc=%.3f c-gap=%.1e I/s=%.4f Ecl=%.2e\n", H->steps, H->s_end, H->dist, R.res_max, R.m.max_coeff(), gap,
                        R.m.istab_s, R.m.e_cl);
            std::fflush(stdout);
            if (ok) {
                nsol++;
                R.strategy = std::string("structured(") + (PX ? "C2,D1" : "none") + (PRM ? ",aux" + std::to_string(PRM) + "-rank1" : std::string()) + ")-varpro-LM+newton-homotopy-q128";
                w.put(fb, std::string(reinterpret_cast<const char*>(xd), sizeof xd));
                w.put(fj, json_line(R));
            }
        }
    }
    w.finish();
    // every end point (accepted or not) in full precision: "<referee residual> x..." for structure analysis / restarts
    if (FILE* g = std::fopen((std::string(argv[1]) + ".hend").c_str(), "w")) {
        for (size_t k = 0; k < X.size(); k++) {
            std::fprintf(g, "%.3e", RE[k]);
            for (auto& v : XE[k]) {
                char q[60];
                quadmath_snprintf(q, sizeof q, "%.36Qg", v);
                std::fprintf(g, " %s", q);
            }
            std::fputc('\n', g);
        }
        std::fclose(g);
    }
    std::printf("PEP(%d,%d,%d): %d of %zu points continued to exact solutions, %.0fs\n", S, P, Q, nsol, X.size(), omp_get_wtime() - T0);
}
