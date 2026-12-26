// stabtest: I_stab/s of tableaus read from "<res> x..." lines, one value per line (compared with the referee by stabcheck.py)
#include <fstream>
#include <iostream>
#include <sstream>

#include "pep_common.hpp"
using namespace pep;
int main(int, char** argv) {
    constexpr int S = PS, NX = S * (S + 1) / 2;
    std::ifstream f(argv[1]);
    std::string line, tok;
    while (std::getline(f, line)) {
        std::istringstream is(line);
        is >> tok;
        double x[NX];
        for (auto& v : x) is >> v;
        double al[S + 1], d[S + 1];
        stab_alphas<double, S>(x, al);
        stab_d<double>(al, S, d);
        std::printf("%.15g\n", istab_from_d(d, S, PQ / 2 + 1) / S);
    }
}
