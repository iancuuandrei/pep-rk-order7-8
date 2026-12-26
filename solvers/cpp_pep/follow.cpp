// follow: quad continuation of near points on the GUIDED system (compile with -DPX -DPI0), printing nodes and weights
#include <omp.h>
#include <fstream>
#include <sstream>
#include "pep_common.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ;
using E = EvalS<Q128, S, P, Q, PX, PI0>;
constexpr int N = E::N, NA = E::NA;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    const int n = atoi(argv[2]), rounds = atoi(argv[3]), per = atoi(argv[4]), K = atoi(argv[5]);
    std::vector<std::vector<double>> X;
    std::string line;
    while (int(X.size()) < n && std::getline(f, line)) {
        std::istringstream is(line);
        double c;
        is >> c;
        std::vector<double> x(N);
        for (auto& v : x) is >> v;
        X.push_back(x);
    }
#pragma omp parallel for schedule(dynamic, 1) num_threads(24)
    for (size_t k = 0; k < X.size(); k++) {
        auto ev = std::make_unique<E>();
        std::vector<Q128> x(X[k].begin(), X[k].end());
        std::string o;
        char b[600];
        for (int r = 0; r <= rounds; r++) {
            double c = r ? watchdog_polish<Q128, E>(*ev, x.data(), per, 1e-33, K) : lm_polish<Q128, E>(*ev, x.data(), 0, 1e-33);
            std::snprintf(b, sizeof b, "  [%zu] round %2d |r|=%.3e c=", k, r, c);
            o += b;
            double mx = 0;
            for (int i = 0; i < N; i++) mx = std::max(mx, std::fabs(double(x[i])));
            for (int i = 1; i < S; i++) {
                double s = 0;
                for (int j = 0; j < i; j++) s += double(x[ia(i, j)]);
                std::snprintf(b, sizeof b, " %.4f", s), o += b;
            }
            o += "  b=";
            for (int i = 0; i < S; i++) std::snprintf(b, sizeof b, " %.3f", double(x[NA + i])), o += b;
            std::snprintf(b, sizeof b, "  maxc=%.4f\n", mx), o += b;
            if (c < 1e-31) break;
        }
#pragma omp critical
        { std::fputs(o.c_str(), stdout); std::fflush(stdout); }
    }
}
