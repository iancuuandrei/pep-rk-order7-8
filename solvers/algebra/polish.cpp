// polish.cpp -- quad-precision (__float128, 113 bit) Levenberg-Marquardt / Gauss-Newton polisher.
//   polish --in a.jsonl --out b.jsonl [--struct NAME] [--it 60] [--maxres 1e-5] [--limit 50]
// Reads solutions written by hunt.exe, continues in quad precision under the same structure and
// reports |r|, the full plain-system residual, singular-value gap and local family dimension.
#define PEP_QUAD
#include <omp.h>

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
    if (l[p] == '"') return l.substr(p + 1, l.find('"', p + 1) - p - 1);
    if (l[p] == '[') return l.substr(p + 1, l.find(']', p) - p - 1);
    return l.substr(p, l.find_first_of(",}", p) - p);
}
static int gaprank(const std::vector<REAL>& sv, double& gap) {
    // largest multiplicative gap among singular values below 1e-6*s0, else full rank
    int r = (int)sv.size();
    gap = 1;
    for (size_t i = 1; i < sv.size(); ++i) {
        double a = (double)sv[i - 1], b = std::max((double)sv[i], 1e-40);
        if (b < 1e-9 * (double)sv[0] && a / b > gap) gap = a / b, r = (int)i;
    }
    if (gap < 1e4) r = (int)sv.size();
    return r;
}

int main(int argc, char** argv) {
    std::string in = arg(argc, argv, "--in", ""), out = arg(argc, argv, "--out", ""), st = arg(argc, argv, "--struct", "");
    int its = atoi(arg(argc, argv, "--it", "60").c_str());
    int limit = atoi(arg(argc, argv, "--limit", "100").c_str());
    int threads = atoi(arg(argc, argv, "--threads", "8").c_str());
    double maxres = atof(arg(argc, argv, "--maxres", "1e-6").c_str());
    double maxc = atof(arg(argc, argv, "--maxc", "1e9").c_str());
    double mu0 = atof(arg(argc, argv, "--mu0", "1e-10").c_str());
    double wexp = atof(arg(argc, argv, "--wexp", "0.5").c_str());
    int qover = atoi(arg(argc, argv, "--q", "0").c_str());
    int pover = atoi(arg(argc, argv, "--p", "0").c_str());
    int vb = atoi(arg(argc, argv, "--v", "1").c_str());
    std::string tab = arg(argc, argv, "--tables", "D:/pep-rk-arena/solvers/algebra/tables.txt");
    Tables T;
    if (!T.load(tab)) return 2;
    std::ifstream fi(in);
    std::string l;
    std::vector<std::string> lines;
    while (std::getline(fi, l))
        if (l.size() > 10 && atof(field(l, "res").c_str()) <= maxres && atof(field(l, "max").c_str()) <= maxc) lines.push_back(l);
    std::sort(lines.begin(), lines.end(), [](auto& a, auto& b) { return atof(field(a, "max").c_str()) < atof(field(b, "max").c_str()); });
    if ((int)lines.size() > limit) lines.resize(limit);
    FILE* fo = out.empty() ? nullptr : fopen(out.c_str(), "a");
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < (int)lines.size(); ++k) {
        const std::string& L = lines[k];
        int s = atoi(field(L, "s").c_str()), p = atoi(field(L, "p").c_str()), q = atoi(field(L, "q").c_str());
        if (qover) q = qover;
        if (pover) p = pover;
        std::string sn = st.empty() ? field(L, "struct") : st;
        Problem P, F;
        P.init(T, s, p, q);
        if (!apply_structure(P, sn)) continue;
        P.set_weights(wexp);
        P.finalize();
        F.init(T, s, p, q);
        F.finalize();
        std::vector<REAL> x;
        std::stringstream sx(field(L, "x"));
        std::string tk;
        while (std::getline(sx, tk, ',')) {
            tk.erase(std::remove(tk.begin(), tk.end(), '"'), tk.end());
            x.push_back(parse(tk));
        }
        std::mt19937_64 rng(k + 1);
        std::normal_distribution<double> N(0, 1);
        x.resize(F.nvar());
        while ((int)x.size() < P.nvar()) x.push_back(0.5 * N(rng));
        Work W, V;
        fit_extras(P, x, W, 3, 1e-24);
        REAL s0 = evaluate(P, x.data(), W, true);
        LMOpt O;
        O.maxit = its;
        O.tol = 1e-62;
        O.big = 1e6;
        O.stall = 1000000;
        O.mu0 = mu0;
        std::vector<REAL> x0 = x;
        LMRes R = lm(P, x, W, O);
        REAL fs = evaluate(F, x.data(), V, true);
        auto svF = singvals(V.J, V.m, V.n);
        evaluate(P, x.data(), W, true);
        auto svP = singvals(W.J, W.m, W.n);
        double gF, gP;
        int rF = gaprank(svF, gF), rP = gaprank(svP, gP);
        double mx = 0, dx = 0;
        for (int i = 0; i < F.nvar(); ++i) {
            mx = std::max(mx, (double)Abs(x[i]));
            dx = std::max(dx, (double)Abs(x[i] - x0[i]));
        }
#pragma omp critical
        {
            Method M;
            unpack(F, x.data(), M);
            printf("#%d PEP(%d,%d,%d) %s |r| %.1e -> %.1e (it %d) full %.1e  max=%.3f moved %.1e  rank plain %d/%d (gap %.0e) struct %d/%d (gap %.0e)\n", k, s, p, q,
                   sn.c_str(), (double)Sqrt(s0), (double)Sqrt(R.ss), R.it, (double)Sqrt(fs), mx, dx, rF, V.n, gF, rP, W.n, gP);
            if (vb) {
                printf("   c:");
                for (int i = 0; i < s; ++i) {
                    REAL c = 0;
                    for (int j = 0; j < i; ++j) c += M.A[i][j];
                    printf(" %.8f", (double)c);
                }
                printf("\n   b:");
                for (int i = 0; i < s; ++i) printf(" %.8f", (double)M.b[i]);
                if (P.nex) {
                    printf("\n   ex:");
                    for (int i = 0; i < P.nex; ++i) printf(" %.8f", (double)x[F.nvar() + i]);
                }
                printf("\n");
            }
            if (vb > 1) {
                printf("   sv(struct):");
                for (auto z : svP) printf(" %.1e", (double)z);
                printf("\n");
            }
            fflush(stdout);
            if (fo) {
                fprintf(fo, "{\"s\":%d,\"p\":%d,\"q\":%d,\"struct\":\"%s\",\"max\":%.6g,\"res\":%.3e,\"nullity\":%d,\"rank_plain\":%d,\"x\":[", s, p, q, sn.c_str(), mx,
                        (double)Sqrt(fs), W.n - rP, rF);
                for (size_t i = 0; i < x.size(); ++i) fprintf(fo, "%s\"%s\"", i ? "," : "", rstr(x[i]).c_str());
                fprintf(fo, "]}\n");
                fflush(fo);
            }
        }
    }
    if (fo) fclose(fo);
}
