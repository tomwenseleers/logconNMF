// Local log-concave multiset NMF on vertical time stacks. Each factor has one
// shared spectrum and two or three independently estimated profiles.
// Observations and offsets use dispersion-adjusted counts per sample.
#include <Rcpp.h>
#include "count_profile.h"
#include "spectral_coordinate.h"
using namespace Rcpp;
namespace {
using namespace logcon_counts;
using std::max;
using std::min;
using std::vector;
struct Part {
    int l, r;
    Vec t, p;
    vector<Vec> h;
    Part(int lo, int hi, int m, int b) : l(lo), r(hi), t(r - l), p(m), h(b, Vec(r - l)) {
        std::iota(t.begin(), t.end(), 0.);
    }
    double mass() const {
        double s = 0;
        for (auto &u : h)
            s += sum(u);
        return s;
    }
    int dim() const {
        int df = -1;
        for (double a : p)
            df += (a > 0);
        for (auto &u : h)
            df += face(t, u);
        return max(df, 0);
    }
};
struct Fit {
    int n, m, b, radius;
    double price;
    const double *y, *bg;
    Vec mu;
    vector<Part> pool;
    int steps = 0;
    Fit(int n, int m, int b, int radius, double price, const double *y, const double *bg)
        : n(n), m(m), b(b), radius(radius), price(price), y(y), bg(bg),
          mu(bg, bg + (size_t)n * m * b) {}
    inline size_t at(int i, int j, int s) const { return i + (size_t)n * (j + m * s); }
    void add(const Part &a, double sign) {
        for (int s = 0; s < b; ++s)
            for (int j = 0; j < m; ++j)
                if (a.p[j] > 0) {
                    const double w = sign * a.p[j];
                    size_t k = at(a.l, j, s);
                    for (double f : a.h[s]) {
                        mu[k] = max(bg[k], mu[k] + f * w);
                        ++k;
                    }
                }
    }
    // Local deviance improvement, measured against leaving this atom out.
    double score(const Part &a, const vector<Window> &w) {
        if (sum(a.p) == 0 || a.mass() == 0)
            return 0;
        double d = 0;
        for (int s = 0; s < b; ++s)
            d += w[s].gain(a.h[s], a.p, 1.);
        return d - price * a.dim();
    }
    void spectra(Part &a, const vector<Window> &w) {
        // Stack just the active rows of H_s. This is equivalent to rbind(Y_s)
        // for the spectral update since the score vanishes on all other rows.
        vector<std::pair<int, int>> active;
        Vec h;
        for (int s = 0; s < b; ++s)
            for (int i = 0; i < a.r - a.l; ++i)
                if (a.h[s][i] > 0) {
                    h.push_back(a.h[s][i]);
                    active.emplace_back(s, i);
                }
        if (!h.size())
            return;
        Vec ys(h.size()), os(h.size());
        double tot = sum(h);
        for (int j = 0; j < m; ++j) {
            for (size_t t = 0; t < h.size(); ++t) {
                const auto &u = w[active[t].first];
                int z = active[t].second * m + j;
                ys[t] = u.y[z];
                os[t] = u.o[z];
            }
            a.p[j] =
                solve_ion(ys.data(), os.data(), h.data(), int(h.size()), tot, a.p[j], price, false)
                    .value;
        }
        double size = sum(a.p);
        if (size > 0) {
            for (double &q : a.p)
                q /= size;
            for (auto &v : a.h)
                for (double &z : v)
                    z *= size;
        } else
            for (auto &v : a.h)
                std::fill(v.begin(), v.end(), 0.);
    }
    void update(int id, bool birth) {
        Part &original = pool[id];
        if (!birth && original.mass() == 0)
            return;
        add(original, -1.);
        vector<Window> w;
        for (int s = 0; s < b; ++s) {
            w.emplace_back(original.r - original.l, m);
            auto &ws = w.back();
            for (int i = original.l; i < original.r; ++i)
                for (int j = 0; j < m; ++j) {
                    size_t k = at(i, j, s), r = (i - original.l) * m + j;
                    ws.y[r] = y[k];
                    ws.o[r] = mu[k];
                }
        }
        double best = score(original, w);
        Part cand = original;
        auto keep = [&]() {
            double value = score(cand, w);
            if (std::isfinite(value) && value > best + 1e-7) {
                original = cand;
                best = value;
                ++steps;
            }
        };
        // Include unrestricted re-entry in the first sweep. Each sample has
        // an independent support and peak position, including the empty set.
        for (int s = 0; s < b; ++s) {
            if (!birth && !sum(cand.h[s]))
                continue;
            double d = 0;
            Vec q = w[s].update(cand.t, cand.p, cand.h[s], 1., price, d);
            cand.h[s].swap(q);
        }
        keep();
        spectra(cand, w);
        keep();
        if (best <= 0)
            for (auto &h : original.h)
                std::fill(h.begin(), h.end(), 0.);
        add(original, 1.);
    }
    // Direct start from local maxima of smoothed, positive Pearson residuals.
    // These maxima only nominate atoms. Adding each requires a decrease
    // in the penalised stack deviance conditional on all accepted atoms.
    void propose(double cutoff) {
        Vec prof(n);
        vector<int> src(n), idx, anchors;
        for (int s = 0; s < b; ++s)
            for (int j = 0; j < m; ++j) {
                Vec r(n);
                for (int t = 0; t < n; ++t) {
                    size_t k = at(t, j, s);
                    r[t] = max(0., y[k] - mu[k]) / std::sqrt(max(1., mu[k]));
                }
                for (int t = 0; t < n; ++t) {
                    double a = (2 * r[t] + r[max(0, t - 1)] + r[min(n - 1, t + 1)]) * .25;
                    if (a > prof[t]) {
                        prof[t] = a;
                        src[t] = s;
                    }
                }
            }
        for (int i = 0; i < n; ++i)
            if (prof[i] >= cutoff && (i == 0 || prof[i] >= prof[i - 1]) &&
                (i == n - 1 || prof[i] > prof[i + 1]))
                idx.push_back(i);
        std::stable_sort(idx.begin(), idx.end(), [&](int i, int j) { return prof[i] > prof[j]; });
        int minsep = max(2, radius / 4);
        for (int i : idx) {
            if (std::any_of(anchors.begin(), anchors.end(),
                            [&](int t) { return std::abs(t - i) < minsep; }))
                continue;
            Part a(max(0, i - radius), min(n, i + radius + 1), m, b);
            for (int j = 0; j < m; ++j) {
                size_t k = at(i, j, src[i]);
                a.p[j] = max(0., y[k] - mu[k] - 2 * std::sqrt(max(1., mu[k])));
            }
            double ss = sum(a.p);
            if (!(ss > 0.))
                continue;
            for (auto &q : a.p)
                q /= ss;
            pool.push_back(a);
            update(int(pool.size()) - 1, true);
            if (pool.back().mass() == 0)
                pool.pop_back();
            else
                anchors.push_back(i);
        }
    }
    double loss() {
        double d = 0;
        for (size_t k = 0; k < mu.size(); ++k)
            d += 2 * (mu[k] - y[k] + (y[k] > 0 ? y[k] * std::log(y[k] / mu[k]) : 0.));
        for (size_t k = 0; k < pool.size(); ++k)
            if (pool[k].mass() > 0)
                d += price * pool[k].dim();
        return d;
    }
};
} // namespace
// [[Rcpp::export]]
List triplet_atoms(NumericVector y, NumericVector bg, int radius, int sweeps, int rounds,
                   double cutoff, double price) {
    IntegerVector dims = y.attr("dim");
    if (dims.size() != 3 || y.size() != bg.size() || dims[0] < 1 || dims[1] < 1 ||
        (dims[2] != 2 && dims[2] != 3) ||
        radius < 2 || sweeps < 0 || rounds < 1 || !std::isfinite(cutoff) || cutoff < 0 ||
        !std::isfinite(price) || price < 0 ||
        std::any_of(
            bg.begin(), bg.end(), [](double x) { return !(x > 0 && std::isfinite(x)); }) ||
        std::any_of(y.begin(), y.end(), [](double x) { return !(x >= 0 && std::isfinite(x)); }))
        stop("Invalid doublet or triplet observations, offsets or controls.");
    int n = dims[0], m = dims[1], b = dims[2];
    Fit f(n, m, b, radius, price, y.begin(), bg.begin());
    std::vector<double> hist = {f.loss()};
    for (int round = 0; round < rounds; ++round) {
        checkUserInterrupt();
        f.propose(cutoff);
        hist.push_back(f.loss());
        for (int i = 0; i < sweeps; ++i) {
            std::vector<int> idx;
            for (size_t j = 0; j < f.pool.size(); ++j)
                if (f.pool[j].mass() > 0)
                    idx.push_back(int(j));
            std::stable_sort(idx.begin(), idx.end(),
                             [&](int i, int j) { return f.pool[i].mass() > f.pool[j].mass(); });
            for (int k : idx)
                f.update(k, i == 0);
            hist.push_back(f.loss());
        }
    }
    int count = 0;
    for (auto &a : f.pool)
        if (a.mass() > 0)
            ++count;
    NumericVector H(static_cast<R_xlen_t>(n) * b * count);
    H.attr("dim") = IntegerVector::create(n, b, count);
    NumericMatrix S(b, count), C(m, count);
    IntegerVector ap(count);
    double violation = 0;
    int k = 0;
    for (size_t j = 0; j < f.pool.size(); ++j) {
        auto &a = f.pool[j];
        if (a.mass() == 0)
            continue;
        for (int c = 0; c < m; ++c)
            C(c, k) = a.p[c];
        double best = -1;
        for (int s = 0; s < b; ++s) {
            S(s, k) = logcon_counts::sum(a.h[s]);
            if (!S(s, k))
                continue;
            double error = 0;
            logcon_counts::face(a.t, a.h[s], &error);
            violation = std::max(violation, error);
            for (int i = a.l; i < a.r; ++i) {
                double ht = a.h[s][i - a.l];
                H[i + static_cast<size_t>(n) * (s + b * k)] = ht / S(s, k);
                if (ht > best) {
                    best = ht;
                    ap[k] = i + 1;
                }
            }
        }
        ++k;
    }
    return List::create(_["H"] = H, _["C"] = C, _["S"] = S, _["apex"] = ap, _["objective"] = hist,
                        _["moves"] = f.steps, _["error"] = violation);
}
