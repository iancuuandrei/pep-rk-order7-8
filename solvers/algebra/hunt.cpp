// hunt.cpp -- multistart LM hunter for PEP(s,p,q) with named structural ansaetze.
//   hunt --s 6 --p 2 --q 7 --struct def --starts 20000 --threads 8 --seed 1 --out file.jsonl
#include <omp.h>

#include <chrono>
#include <map>
#include <set>

#include "pep_engine.hpp"
#include "structures.hpp"

using namespace pep;

static std::string arg(int argc, char** argv, const char* k, const char* d) {
    for (int i = 1; i + 1 < argc; ++i)
        if (!std::strcmp(argv[i], k)) return argv[i + 1];
    return d;
}

int main(int argc, char** argv) {
    int s = atoi(arg(argc, argv, "--s", "6").c_str());
    int p = atoi(arg(argc, argv, "--p", "2").c_str());
    int q = atoi(arg(argc, argv, "--q", "7").c_str());
    std::string st = arg(argc, argv, "--struct", "none");
    long starts = atol(arg(argc, argv, "--starts", "1000").c_str());
    int threads = atoi(arg(argc, argv, "--threads", "8").c_str());
    long seed = atol(arg(argc, argv, "--seed", "1").c_str());
    int maxit = atoi(arg(argc, argv, "--maxit", "400").c_str());
    double big = atof(arg(argc, argv, "--big", "60").c_str());
    double sigA = atof(arg(argc, argv, "--siga", "0.6").c_str());
    double tmax = atof(arg(argc, argv, "--tmax", "1e9").c_str());
    int maxsol = atoi(arg(argc, argv, "--maxsol", "1000000").c_str());
    std::string out = arg(argc, argv, "--out", "");
    std::string tab = arg(argc, argv, "--tables", "D:/pep-rk-arena/solvers/algebra/tables.txt");
    double wexp = atof(arg(argc, argv, "--wexp", "0.5").c_str());
    double tol = atof(arg(argc, argv, "--tol", "1e-24").c_str());
    int refine = atoi(arg(argc, argv, "--refine", "0").c_str());
    int refit = atoi(arg(argc, argv, "--refit", "20000").c_str());
    double stallfac = atof(arg(argc, argv, "--stallfac", "0.7").c_str());
    int verbose = atoi(arg(argc, argv, "--v", "1").c_str());
    int nocheck = atoi(arg(argc, argv, "--nocheck", "0").c_str());

    Tables T;
    if (!T.load(tab)) {
        fprintf(stderr, "cannot load %s\n", tab.c_str());
        return 2;
    }
    Problem P;
    P.init(T, s, p, q);
    if (!apply_structure(P, st)) {
        fprintf(stderr, "unknown structure %s\n", st.c_str());
        return 2;
    }
    P.set_weights(wexp);
    P.finalize();
    Problem F;  // full plain system for verification
    F.init(T, s, p, q);
    F.finalize();
    LMOpt O;
    O.maxit = maxit;
    O.big = big;
    O.tol = tol;
    O.stallfac = stallfac;
    std::vector<std::pair<double, std::vector<REAL>>> pool;

    omp_set_num_threads(threads);
    long found = 0, done = 0;
    std::vector<REAL> best;
    double bestss = 1e300;
    std::vector<double> finals;
    FILE* fo = out.empty() ? nullptr : fopen(out.c_str(), "a");
    auto t0 = std::chrono::steady_clock::now();
    auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
#pragma omp parallel
    {
        Work W, V;
#pragma omp for schedule(dynamic, 4)
        for (long k = 0; k < starts; ++k) {
            if (el() > tmax || found >= maxsol) continue;
            std::mt19937_64 rng(seed * 1000003ULL + k);
            std::vector<REAL> x;
            init_point(P, st, rng, sigA, x);
            fit_extras(P, x, W, 2, 1e-3);
            LMRes R = lm(P, x, W, O);
#pragma omp atomic
            ++done;
            bool isok = R.ok;
            double fs = 1e300;
            if (isok) {
                std::vector<REAL> y(x.begin(), x.begin() + F.nvar());
                fs = evaluate(F, y.data(), V, true);
                if (!(fs < 1e-20) && !nocheck) isok = false;
            }
#pragma omp critical
            {
                if (R.ss < bestss) {
                    bestss = R.ss;
                    best = x;
                }
                finals.push_back(R.ss);
                if (refine && !isok) pool.push_back({R.ss, x});
                if (isok) {
                    ++found;
                    auto svF = singvals(V.J, V.m, V.n);
                    evaluate(P, x.data(), W, true);
                    auto svP = singvals(W.J, W.m, W.n);
                    double mx = 0;
                    for (int i = 0; i < F.nvar(); ++i) mx = std::max(mx, std::fabs(x[i]));
                    if (verbose) {
                        Method M;
                        unpack(F, x.data(), M);
                        printf("[%7.1fs] sol#%ld start %ld it=%d full|r|=%.1e max=%.3f rank full %d/%d(n=%d) struct %d/%d(n=%d) svmin=%.1e\n   c:",
                               el(), found, k, R.it, std::sqrt(fs), mx, numrank(svF), V.m, V.n, numrank(svP), W.m, W.n, svP.back());
                        for (int i = 0; i < s; ++i) {
                            double c = 0;
                            for (int j = 0; j < i; ++j) c += M.A[i][j];
                            printf(" %.6f", c);
                        }
                        printf("\n   b:");
                        for (int i = 0; i < s; ++i) printf(" %.6f", M.b[i]);
                        if (P.nex) {
                            printf("\n   ex:");
                            for (int i = 0; i < P.nex; ++i) printf(" %.8f", x[F.nvar() + i]);
                        }
                        printf("\n");
                        fflush(stdout);
                    }
                    if (fo) {
                        fprintf(fo, "{\"s\":%d,\"p\":%d,\"q\":%d,\"struct\":\"%s\",\"max\":%.6g,\"res\":%.3e,\"nullity\":%d,\"x\":[", s, p, q,
                                st.c_str(), mx, std::sqrt(fs), W.n - numrank(svP));
                        for (size_t i = 0; i < x.size(); ++i) fprintf(fo, "%s%.17g", i ? "," : "", x[i]);
                        fprintf(fo, "]}\n");
                        fflush(fo);
                    }
                }
            }
        }
    }
    std::sort(finals.begin(), finals.end());
    printf("done %ld starts in %.1fs, found %ld; best |r|=%.3e; quantiles |r|:", done, el(), found, std::sqrt(bestss));
    for (double z : {0.01, 0.1, 0.25, 0.5})
        if (!finals.empty()) printf(" %.2e", std::sqrt(finals[(size_t)(z * (finals.size() - 1))]));
    printf("   [n=%d]\n", P.nvar());
    if (refine) {
        std::sort(pool.begin(), pool.end(), [](auto& a, auto& b) { return a.first < b.first; });
        int K = std::min<int>(refine, (int)pool.size());
#pragma omp parallel for schedule(dynamic, 1)
        for (int k = 0; k < K; ++k) {
            Work W;
            LMOpt O2 = O;
            O2.maxit = refit;
            O2.stall = 400;
            O2.stallfac = 0.98;
            auto x = pool[k].second;
            LMRes R = lm(P, x, W, O2);
            Method M;
            unpack(P, x.data(), M);
            evaluate(P, x.data(), W, true);
            auto sv = singvals(W.J, W.m, W.n);
#pragma omp critical
            {
                double mx = 0;
                for (int i = 0; i < F.nvar(); ++i) mx = std::max(mx, std::fabs(x[i]));
                printf("refine #%d: |r| %.2e -> %.2e it=%d max=%.2f sv tail %.1e %.1e %.1e %.1e\n   c:", k, std::sqrt(pool[k].first), std::sqrt(R.ss), R.it, mx,
                       sv[sv.size() - 1], sv[sv.size() - 2], sv[sv.size() - 3], sv[sv.size() - 4]);
                for (int i = 0; i < s; ++i) {
                    double c = 0;
                    for (int j = 0; j < i; ++j) c += M.A[i][j];
                    printf(" %.5f", c);
                }
                printf("\n   b:");
                for (int i = 0; i < s; ++i) printf(" %.5f", M.b[i]);
                printf("\n");
                if (fo) {
                    fprintf(fo, "{\"s\":%d,\"p\":%d,\"q\":%d,\"struct\":\"%s\",\"max\":%.6g,\"res\":%.3e,\"nullity\":-1,\"refined\":1,\"x\":[", s, p, q, st.c_str(), mx, std::sqrt(R.ss));
                    for (size_t i = 0; i < x.size(); ++i) fprintf(fo, "%s%.17g", i ? "," : "", x[i]);
                    fprintf(fo, "]}\n");
                    fflush(fo);
                }
            }
        }
    }
    if (!found && !best.empty() && verbose > 1) {
        Method M;
        unpack(P, best.data(), M);
        printf("best c:");
        for (int i = 0; i < s; ++i) {
            double c = 0;
            for (int j = 0; j < i; ++j) c += M.A[i][j];
            printf(" %.6f", c);
        }
        printf("\nbest b:");
        for (int i = 0; i < s; ++i) printf(" %.6f", M.b[i]);
        printf("\n");
    }
    if (fo) fclose(fo);
    return 0;
}
