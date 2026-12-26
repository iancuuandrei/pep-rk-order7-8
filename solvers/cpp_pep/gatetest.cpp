// gatetest: the acceptance gate must reject NaN, Inf, huge and slightly perturbed tableaux and accept an exact one.
//   gatetest_S_P_Q pool/sol_S_P_Q*.jsonl-derived x on stdin (one solution, N numbers with 36 digits)
#include <iostream>

#include "pep_common.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ, N = S * (S + 1) / 2;
int main() {
    std::vector<Q128> x(N);
    std::string t;
    for (auto& v : x) std::cin >> t, v = strtoflt128(t.c_str(), nullptr);
    Record R;
    int bad = 0;
    auto chk = [&](const char* name, const std::vector<Q128>& y, bool want) {
        const bool got = referee_gate<S, P, Q>(y, R, 1e-28);
        std::printf("  %-34s res=%.2e -> %s  %s\n", name, R.res_max, got ? "accepted" : "rejected", got == want ? "ok" : "WRONG");
        bad += got != want;
    };
    chk("exact solution", x, true);
    for (int k : {0, N / 2, N - 1}) {
        auto y = x;
        y[k] = Q128(NAN);
        chk("one NaN entry", y, false);
        y = x, y[k] = Q128(INFINITY);
        chk("one Inf entry", y, false);
        y = x, y[k] += Q128(1e-20);
        chk("entry perturbed by 1e-20", y, false);
    }
    chk("all NaN", std::vector<Q128>(N, Q128(NAN)), false);
    chk("all zero", std::vector<Q128>(N, Q128(0)), false);
    std::printf("gate test PEP(%d,%d,%d): %s\n", S, P, Q, bad ? "FAILED" : "passed");
    return bad != 0;
}
