// relsearch: exhaustive search for hidden linear relations between natural stage vectors at a not-fully-converged double root.
// Trivial (identically satisfied) relations have defect <~ res ; hidden ones have defect ~ sqrt(res) ; independent sets O(1e-3).
//   relsearch_S_P_Q_xT iI rR  file line maxm lo hi [prelam]     file: "<res> x..." (decimal strings)
#include <omp.h>

#include <fstream>
#include <array>
#include <functional>
#include <map>
#include <set>
#include <sstream>

#include "pep_module.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ, RM = PRM, n = S - RM;  // main stages 0, RM+1..S-1
typedef std::array<Q128, n> Vn;
int mainst(int k) { return k == 0 ? 0 : k + RM; }
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    std::string line, tok;
    for (int k = 0; k <= atoi(argv[2]); k++) std::getline(f, line);
    const int maxm = atoi(argv[3]);
    const double lo = atof(argv[4]), hi = atof(argv[5]);
    std::istringstream is(line);
    is >> tok;
    using PM = Param<S, RM>;
    std::vector<Q128> x(PM::NX);
    for (auto& v : x) is >> tok, v = strtoflt128(tok.c_str(), nullptr);
    if (argc > 6) {  // first satisfy the known module relation, leaving only the unknown hidden direction
        using Em = EvalM<Q128, S, P, Q, PX, PI0, PRM>;
        auto em = std::make_unique<Em>();
        std::vector<Q128> y(Em::N);
        PM::fromx(x.data(), y.data());
        double sg[2];
        module_lambda<S, Q128>(x.data(), &y[Em::NT], sg);
        std::printf("relation defects %.1e %.1e ", sg[0], sg[1]);
        std::printf("-> augmented LM |F| = %.2e\n", lm_polish<Q128, Em>(*em, y.data(), atoi(argv[6]), 2e-33));
        PM::tox(y.data(), x.data());
    }
    Record R;
    referee_gate<S, P, Q>(x, R, 1e-30);
    std::printf("referee residual %.2e\n", R.res_max);
    constexpr int NA = S * (S - 1) / 2;
    std::vector<Q128> c(S);
    for (int i = 0; i < S; i++) { c[i] = 0; for (int j = 0; j < i; j++) c[i] += x[ia(i, j)]; }
    typedef std::array<Q128, S> Vs;
    auto Af = [&](const Vs& v) { Vs o; for (int i = 0; i < S; i++) { o[i] = 0; for (int j = 0; j < i; j++) o[i] += x[ia(i, j)] * v[j]; } return o; };
    auto pw = [&](int k) { Vs o; for (int i = 0; i < S; i++) { o[i] = 1; for (int q = 0; q < k; q++) o[i] *= c[i]; } return o; };
    auto rst = [&](const Vs& v) { Vn o; for (int k = 0; k < n; k++) o[k] = v[mainst(k)]; return o; };
    auto sub = [&](Vs a, const Vs& b, Q128 g) { for (int i = 0; i < S; i++) a[i] -= g * b[i]; return a; };
    auto Mm = [&](const Vn& v) { Vn o; for (int i = 0; i < n; i++) { o[i] = 0; for (int j = 0; j < i; j++) o[i] += x[ia(mainst(i), mainst(j))] * v[j]; } return o; };
    auto Ms = [&](const Vn& v) { Vn o; for (int j = 0; j < n; j++) { o[j] = 0; for (int i = j + 1; i < n; i++) o[j] += x[NA + mainst(i)] * v[i] * x[ia(mainst(i), mainst(j))]; o[j] /= x[NA + mainst(j)]; } return o; };
    auto Cc = [&](Vn v) { for (int i = 0; i < n; i++) v[i] *= c[mainst(i)]; return v; };
    auto ls = [&](Vn a, const Vn& b, Q128 g) { for (int i = 0; i < n; i++) a[i] -= g * b[i]; return a; };
    std::vector<std::pair<std::string, Vn>> D;
    auto add = [&](const char* nm, const Vn& v) { D.push_back({nm, v}); };
    const Vn e = rst(pw(0)), c1 = rst(pw(1)), c2 = rst(pw(2)), c3 = rst(pw(3)), c4 = rst(pw(4));
    const Vn w = rst(sub(Af(pw(2)), pw(3), Q128(1) / 3)), z = rst(sub(Af(pw(3)), pw(4), Q128(1) / 4));
    Vn be;
    { int jb = 1; for (int j = 1; j <= RM; j++) if (fabsq(x[ia(S - 1, j)]) > fabsq(x[ia(S - 1, jb)])) jb = j; for (int k = 0; k < n; k++) be[k] = k == 0 ? Q128(0) : x[ia(mainst(k), jb)]; }
    const Vn d2 = ls(ls(Ms(c1), e, Q128(0.5)), c2, Q128(-0.5)), d3 = ls(ls(Ms(c2), e, Q128(1) / 3), c3, Q128(-1) / 3);
    add("1", e), add("c", c1), add("c2", c2), add("c3", c3), add("d2", d2), add("w", w), add("beta", be), add("d3", d3), add("Cd2", Cc(d2)), add("M*d2", Ms(d2)), add("Md2", Mm(d2));
    add("Cw", Cc(w)), add("z", z), add("Mw", Mm(w)), add("M*w", Ms(w)), add("c4", c4), add("Cbeta", Cc(be)), add("Mbeta", Mm(be)), add("M*beta", Ms(be));
    add("CCd2", Cc(Cc(d2))), add("CM*d2", Cc(Ms(d2))), add("M*Cd2", Ms(Cc(d2))), add("M*M*d2", Ms(Ms(d2))), add("Cd3", Cc(d3)), add("M*d3", Ms(d3));
    add("MCw", Mm(Cc(w))), add("MMw", Mm(Mm(w))), add("CMw", Cc(Mm(w))), add("Mz", Mm(z)), add("Cz", Cc(z)), add("CCw", Cc(Cc(w)));
    const int nd = int(D.size());
    for (auto& d : D) { Q128 s = 0; for (auto& v : d.second) s += v * v; s = sqrtq(s); for (auto& v : d.second) v /= s; }
    std::map<std::vector<int>, double> hits;
    long visited = 0;
#pragma omp parallel for schedule(dynamic, 1) collapse(2) reduction(+ : visited)
    for (int a = 0; a < nd; a++)
        for (int b = 0; b < nd; b++) {
            if (b <= a) continue;
            std::vector<int> id;
            std::vector<Vn> q;
            auto push = [&](int k) -> int {  // 0 = independent, 1 = hidden relation, 2 = trivial
                Vn v = D[k].second;
                for (int pass = 0; pass < 2; pass++)
                    for (auto& u : q) { Q128 s = 0; for (int i = 0; i < n; i++) s += u[i] * v[i]; for (int i = 0; i < n; i++) v[i] -= s * u[i]; }
                Q128 s = 0;
                for (auto& t : v) s += t * t;
                s = sqrtq(s);
                const double ds = double(s);
                visited++;
                if (ds < lo) return 2;
                if (ds < hi) return 1;
                for (auto& t : v) t /= s;
                q.push_back(v), id.push_back(k);
                return 0;
            };
            auto report = [&](int k) {  // minimal support: drop members with negligible coefficient (least squares in quad)
                std::vector<int> s = id;
                s.push_back(k);
                bool ch = true;
                while (ch && s.size() > 2) {
                    ch = false;
                    for (size_t o = 0; o < s.size(); o++) {
                        std::vector<Vn> qq;
                        double mn = 1;
                        for (size_t j = 0; j < s.size(); j++) {
                            if (j == o) continue;
                            Vn v = D[s[j]].second;
                            for (int pass = 0; pass < 2; pass++) for (auto& u : qq) { Q128 t = 0; for (int i = 0; i < n; i++) t += u[i] * v[i]; for (int i = 0; i < n; i++) v[i] -= t * u[i]; }
                            Q128 t = 0; for (auto& g : v) t += g * g; t = sqrtq(t); mn = std::min(mn, double(t)); for (auto& g : v) g /= t; qq.push_back(v);
                        }
                        if (mn < hi) { s.erase(s.begin() + o), ch = true; break; }
                    }
                }
                std::sort(s.begin(), s.end());
#pragma omp critical
                if (!hits.count(s)) hits[s] = 1;
            };
            std::function<void(int)> rec = [&](int last) {
                if (int(id.size()) >= maxm) return;
                for (int k = last + 1; k < nd; k++) {
                    const int r = push(k);
                    if (r == 1) report(k);
                    if (r != 0) continue;
                    rec(k);
                    q.pop_back(), id.pop_back();
                }
            };
            int r = push(a);
            if (r) continue;
            r = push(b);
            if (r == 1) report(b);
            if (r) continue;
            rec(b);
        }
    std::printf("%ld sets visited, %zu minimal hidden relations (defect in [%.0e, %.0e])\n", visited, hits.size(), lo, hi);
    std::vector<std::pair<int, std::vector<int>>> L;
    for (auto& h : hits) { int s = 0; for (int k : h.first) s += k; L.push_back({int(h.first.size()) * 100 + s, h.first}); }
    std::sort(L.begin(), L.end());
    for (size_t i = 0; i < L.size() && i < 40; i++) { std::printf("   {"); for (int k : L[i].second) std::printf(" %s", D[k].first.c_str()); std::printf(" }\n"); }
}
