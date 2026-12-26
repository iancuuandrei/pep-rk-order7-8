// Newton homotopy finalisation in __float128.
//   F_I(t) = s^2 F_I(t0),  s: 1 -> 0,   I = maximal independent subset of equations (pivoted QR of J^T).
// The zeros reached by the search are frequently DOUBLE roots of the raw equations (t - t* ~ sqrt(residual)); the path is
// analytic in s = sqrt(lambda), so high-order extrapolation in s walks into them although LM only creeps.
#pragma once
#include "pep_common.hpp"

namespace pep {
typedef std::vector<Q128> Vq;

template <int S, int P, int Q, int TX, int I0, int RM> struct Homotopy {
    using E = EvalG<Q128, S, P, Q, TX, I0, RM>;
    using PM = Param<S, RM>;
    static constexpr int NT = E::N, M = E::M, N = PM::NX;

    std::unique_ptr<E> ev = std::make_unique<E>();
    std::vector<Q128> J = Vq(size_t(M) * NT), r = Vq(M), A, tau, r0;
    std::vector<int> I;
    int rk = 0;
    double tail[8] = {0};
    std::vector<int> cand, pm;
    std::vector<double> dg;
    // pivoted QR of J^T at t; rank candidates = positions of log-gaps in the diagonal, largest rank first
    void analyse(const Vq& t) {
        ev->resjac(t.data(), r.data(), reinterpret_cast<Q128(*)[NT]>(J.data()));
        Vq B(size_t(NT) * M), ta(M);
        for (int i = 0; i < NT; i++)
            for (int k = 0; k < M; k++) B[size_t(i) * M + k] = J[size_t(k) * NT + i];
        pm.assign(M, 0);
        const int full = qrcp<Q128>(B.data(), NT, M, ta.data(), pm.data(), Q128(1e-30));
        dg.assign(full, 0);
        for (int i = 0; i < full; i++) dg[i] = double(fabsq(B[size_t(i) * M + i]) / fabsq(B[0]));
        std::vector<std::pair<double, int>> g;
        for (int i = 1; i < full; i++)
            if (dg[i] < 1e-7 && dg[i - 1] / dg[i] > 15) g.push_back({-std::log10(dg[i - 1] / dg[i]), i});
        std::sort(g.begin(), g.end());
        cand.clear();
        for (size_t i = 0; i < g.size() && i < 4; i++) cand.push_back(g[i].second);
        std::sort(cand.rbegin(), cand.rend());
        if (cand.empty() || full < NT) cand.push_back(full);
        for (int k = 0; k < 8; k++) tail[k] = full - 8 + k >= 0 ? dg[full - 8 + k] : 0;
    }
    void use_rank(int rank_, const Vq& t) {
        rk = rank_;
        ev->res(t.data(), r.data());
        I.assign(pm.begin(), pm.begin() + rk);
        r0.assign(rk, 0);
        for (int k = 0; k < rk; k++) r0[k] = r[I[k]];
    }
    // one min-norm Newton step towards F_I = lam r0 ; returns |dx|_inf
    double step(Vq& t, Q128 lam) {
        ev->resjac(t.data(), r.data(), reinterpret_cast<Q128(*)[NT]>(J.data()));
        A.assign(size_t(NT) * rk, 0);  // column-major: column k = gradient of row I[k]
        for (int k = 0; k < rk; k++)
            for (int i = 0; i < NT; i++) A[size_t(k) * NT + i] = J[size_t(I[k]) * NT + i];
        tau.assign(rk, 0);
        Vq z(rk);
        for (int k = 0; k < rk; k++) {
            Q128* c = &A[size_t(k) * NT];
            Q128 s = 0;
            for (int i = k; i < NT; i++) s += c[i] * c[i];
            Q128 al = sqrtq(s);
            if (al == 0) return 1e300;
            if (c[k] > 0) al = -al;
            const Q128 v0 = c[k] - al;
            tau[k] = -v0 / al;
            for (int i = k + 1; i < NT; i++) c[i] /= v0;
            c[k] = al;
            for (int j = k + 1; j < rk; j++) {
                Q128* d = &A[size_t(j) * NT];
                Q128 w = d[k];
                for (int i = k + 1; i < NT; i++) w += c[i] * d[i];
                w *= tau[k];
                d[k] -= w;
                for (int i = k + 1; i < NT; i++) d[i] -= w * c[i];
            }
        }
        for (int k = 0; k < rk; k++) {  // R^T z = -(r_I - lam r0)
            Q128 w = lam * r0[k] - r[I[k]];
            for (int j = 0; j < k; j++) w -= A[size_t(k) * NT + j] * z[j];
            z[k] = w / A[size_t(k) * NT + k];
        }
        Vq y(NT, 0);
        for (int k = 0; k < rk; k++) y[k] = z[k];
        for (int k = rk - 1; k >= 0; k--) {
            const Q128* c = &A[size_t(k) * NT];
            Q128 w = y[k];
            for (int i = k + 1; i < NT; i++) w += c[i] * y[i];
            w *= tau[k];
            y[k] -= w;
            for (int i = k + 1; i < NT; i++) y[i] -= w * c[i];
        }
        double m = 0;
        for (int i = 0; i < NT; i++) m = nmax(m, std::fabs(double(y[i])));
        const Q128 sc = m > 0.3 ? Q128(0.3 / m) : Q128(1);
        for (int i = 0; i < NT; i++) t[i] += sc * y[i];
        return m;
    }
    bool correct(Vq& t, Q128 lam, int maxit, double tol, int& its) {
        double prev = 1e300;
        for (its = 1; its <= maxit; its++) {
            const double m = step(t, lam);
            if (!(m < 1e3) || (its > 2 && m > 0.5 * prev)) return false;
            if (m < tol) return true;
            prev = m;
        }
        return false;
    }

    // walk s: 1 -> 0 from t (overwritten by the end point); returns the s reached
    double walk(Vq& t, int maxsteps, int& st) {
        std::vector<Q128> L{Q128(1)};
        std::vector<Vq> Y{t};
        double h = 2e-3;
        int its = 0, bad = 0;
        for (st = 0; st < maxsteps; st++) {
            const double s0 = double(L.back());
            if (s0 < 1e-11) break;
            h = std::min(h, 0.6 * s0);
            const Q128 s = L.back() - Q128(h);
            const int n = std::min<int>(7, int(L.size()));
            Vq p(NT, 0);
            for (int a = 0; a < n; a++) {
                const size_t ka = L.size() - 1 - a;
                Q128 c = 1;
                for (int b = 0; b < n; b++)
                    if (b != a) c *= (s - L[L.size() - 1 - b]) / (L[ka] - L[L.size() - 1 - b]);
                for (int i = 0; i < NT; i++) p[i] += c * Y[ka][i];
            }
            // near a double root sigma_min ~ s: the attainable step accuracy is eps/s, hence the s-dependent tolerance
            if (correct(p, s * s, 5, std::max(1e-19, 1e-7 * s0 * s0), its)) {
                L.push_back(s), Y.push_back(p);
                if (L.size() > 9) L.erase(L.begin()), Y.erase(Y.begin());
                h *= its <= 2 ? 1.9 : its == 3 ? 1.3 : 0.9;
                bad = 0;
                double mx = 0;
                for (auto& v : p) mx = nmax(mx, std::fabs(double(v)));
                if (!(mx < 200)) break;
            } else {
                h *= 0.35;
                if (++bad > 14) break;
            }
        }
        t = Y.back();
        return double(L.back());
    }
    double res_ref = 1, res_ref2 = 1;
    Record rec;
    bool referee(const Vq& t, Vq& x, double accept) {  // the referee's own rows at the (unrounded) tableau
        x.assign(N, 0);
        PM::tox(t.data(), x.data());
        const bool ok = referee_gate<S, P, Q>(x, rec, accept);
        res_ref = rec.res_max, res_ref2 = rec.res_l2;
        return ok;
    }
    int steps = 0, rank_used = 0;
    double s_end = 1, dist = 0;
    // t0 -> exact solution x ; true when the referee rows are below accept.  tend = structured end point
    Vq tend;
    bool run(const Vq& t0, Vq& x, double accept, int prepolish = 15, int maxsteps = 900) {
        Vq t = t0;
        steps = 0, rank_used = 0, s_end = 1, dist = 0;
        lm_polish<Q128, E>(*ev, t.data(), prepolish, 2e-33);
        tend = t;
        if (referee(t, x, accept)) { rank_used = -1, s_end = 0; return true; }
        double best = res_ref;
        Vq xb = x;
        analyse(t);
        for (int c : cand) {
            Vq y = t, xx;
            use_rank(c, t);
            int st;
            const double s = walk(y, maxsteps, st);
            referee(y, xx, accept);
            steps += st;
            if (res_ref < best) {
                best = res_ref, xb = xx, tend = y, rank_used = c, s_end = s, dist = 0;
                for (int i = 0; i < NT; i++) dist = nmax(dist, std::fabs(double(y[i] - t0[i])));
            }
            if (best < accept) break;
        }
        x = xb;
        const bool ok = referee_gate<S, P, Q>(x, rec, accept);
        res_ref = rec.res_max, res_ref2 = rec.res_l2;
        return ok;
    }
};
}  // namespace pep
