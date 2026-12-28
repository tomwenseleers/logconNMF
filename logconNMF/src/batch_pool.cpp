// Pool original-channel candidate spectra in decreasing order of purity.
// The interval index limits comparisons to overlapping aligned windows.
#include <RcppEigen.h>
#include <numeric>
#include <vector>
#include <unordered_map>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "count_profile.h"
using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using std::vector;
#include "conditional_nnls.h"
using logcon_nnls::cone_solve;
using logcon_nnls::weighted_scan;

namespace {
using VI = std::vector<int>;
using VD = std::vector<double>;
double length2(const double *x, int m) {
    long double total = 0;
    for (int j = 0; j < m; j++)
        total += x[j] * x[j];
    return std::max(std::sqrt(static_cast<double>(total)), 1.e-80);
}
double cols(const double *x, int m) {
    long double s = 0;
    for (int i = 0; i < m; i++)
        s += x[i];
    return static_cast<double>(s);
}
struct Pool {
    int m;
    double origin, size;
    vector<VectorXd> raw, Q;
    VD lo, hi, norm;
    std::unordered_map<long long, VI> bin;
    long long key(double x) const {
        return static_cast<long long>(std::floor((x - origin) / size));
    }
    void include(int id, long long start, long long end) {
        for (long long z = start; z <= end; z++)
            bin[z].push_back(id);
    }
    void grow(int id, double left, double right) {
        long long oldlo = key(lo[id]), oldhi = key(hi[id]);
        lo[id] = std::min(left, lo[id]);
        hi[id] = std::max(right, hi[id]);
        include(id, key(lo[id]), oldlo - 1);
        include(id, oldhi + 1, key(hi[id]));
    }
    VI query(double left, double right, const double *u) const {
        VI near;
        for (long long z = key(left), last = key(right); z <= last; z++) {
            auto it = bin.find(z);
            if (it != bin.end())
                for (int i : it->second)
                    if (hi[i] >= left && lo[i] <= right)
                        near.push_back(i);
        }
        std::sort(near.begin(), near.end());
        near.erase(std::unique(near.begin(), near.end()), near.end());
        vector<std::pair<double, int>> scores;
        scores.reserve(near.size());
        for (int i : near) {
            double s = 0;
            const double *p = Q[i].data();
            for (int j = 0; j < m; j++)
                s += p[j] * u[j];
            scores.emplace_back(-s, i);
        }
        int n = std::min(8, (int)near.size());
        std::partial_sort(scores.begin(), scores.begin() + n, scores.end());
        near.resize(n);
        for (int j = 0; j < n; j++)
            near[j] = scores[j].second;
        return near;
    }
    MatrixXd basis(const VI &js) const {
        MatrixXd A(m, js.size());
        for (size_t j = 0; j < js.size(); j++)
            A.col(j) = Q[js[j]];
        return A;
    }
    void propose(double left, double right, const double *v) {
        Eigen::Map<const VectorXd> row(v, m);
        VectorXd u = row / length2(v, m);
        VI js = query(left, right, u.data());
        // The residual includes all channels. A pure donor may grow
        // its interval, while an explained mixture adds no new direction.
        if (!js.empty()) {
            MatrixXd A = basis(js);
            VectorXd w = cone_solve(A, u);
            if ((u - A * w).squaredNorm() < 1 - .98 * .98) {
                Eigen::Index best;
                w.maxCoeff(&best);
                int donor = js[best];
                if (Q[donor].dot(u) > .98)
                    grow(donor, left, right);
                return;
            }
        }
        int id = lo.size();
        lo.push_back(left);
        hi.push_back(right);
        raw.emplace_back(row);
        Q.push_back(u);
        norm.push_back(cols(u.data(), m));
        include(id, key(left), key(right));
    }
    void assign(double left, double right, const double *v, double total, int *row,
                double *out) const {
        VI js = query(left, right, v);
        if (js.empty())
            return;
        MatrixXd A = basis(js);
        Eigen::Map<const VectorXd> orig(v, m);
        VectorXd w = cone_solve(A, orig / length2(v, m));
        for (size_t j = 0; j < js.size(); j++)
            w[j] *= norm[js[j]];
        double denom = cols(w.data(), js.size());
        if (denom > 0.)
            for (size_t j = 0; j < js.size(); j++) {
                if (w[j] > 0.) {
                    row[j] = js[j] + 1;
                    out[j] = total * w[j] / denom;
                }
            }
    }
};
struct Span {
    int lo = -1;
    VD h;
    void project(const VD &t) {
        int l = 0, r = (int)h.size();
        while (l < r && h[l] <= 0.)
            ++l;
        while (r > l && h[r - 1] <= 0.)
            --r;
        if (l == r) {
            lo = -1;
            h.clear();
            return;
        }
        VD v(h.begin() + l, h.begin() + r);
        VD axis(t.begin() + lo + l, t.begin() + lo + r);
        auto u = logcon_counts::shape(axis, v);
        const double scale = cols(v.data(), v.size()) / std::max(1.e-80, cols(u.data(), u.size()));
        for (double &x : u)
            x *= scale;
        h = std::move(u);
        lo += l;
    }
};
} // anonymous namespace

// The storage backend supplies one candidate at a time.
void read_pool_candidate(SEXP ptr, int row, int width, double *out);

// [[Rcpp::export]]
List pool_candidates(List raw, int channels, NumericVector left, NumericVector right,
                     IntegerVector order, IntegerVector sample, IntegerVector index, double size) {
    if (raw.size() < 1 || channels < 1 || !left.size() || left.size() != right.size() ||
        left.size() != order.size() || left.size() != sample.size() ||
        left.size() != index.size() || size <= 0. || !std::isfinite(size))
        stop("Invalid spectral input");
    Pool g;
    g.origin = *std::min_element(left.begin(), left.end());
    g.size = size;
    g.m = channels;
    VD spectrum(channels);
    for (int idx : order) {
        if (idx < 1 || idx > order.size())
            stop("Invalid row index");
        int i = idx - 1;
        if (sample[i] < 1 || sample[i] > raw.size())
            stop("Invalid row index");
        if (index[i] < 1 || !(std::isfinite(left[i]) && std::isfinite(right[i])) ||
            left[i] > right[i] || (right[i] - left[i]) / size > 1e5 ||
            !std::isfinite((right[i] - g.origin) / size) || (right[i] - g.origin) / size > 1.e12)
            stop("Invalid band or ion index");
        read_pool_candidate(raw[sample[i] - 1], index[i] - 1, channels, spectrum.data());
        g.propose(left[i], right[i], spectrum.data());
        if (!(i % 2048))
            checkUserInterrupt();
    }
    int n = g.lo.size();
    MatrixXd P(n, g.m);
    NumericMatrix band(n, 2);
    for (int j = 0; j < n; j++) {
        band(j, 0) = g.lo[j];
        band(j, 1) = g.hi[j];
        P.row(j) = g.raw[j].transpose();
    }
    vector<VectorXd>().swap(g.raw);
    XPtr<Pool> context(new Pool(std::move(g)), true);
    return List::create(_["p"] = P, _["bands"] = band, _["pool"] = context);
}

// [[Rcpp::export]]
List pool_weights(SEXP ptr, NumericMatrix spectra, NumericVector total, NumericVector left,
                  NumericVector right, int threads) {
    XPtr<Pool> g(ptr);
    const int n = spectra.ncol(), m = spectra.nrow();
    if (!g.get() || left.size() != n || right.size() != n || total.size() != n || m != g->m ||
        threads < 1)
        stop("Incompatible input");
    for (int i = 0; i < n; ++i)
        if (!(std::isfinite(left[i]) && std::isfinite(right[i])) || left[i] > right[i] ||
            (right[i] - left[i]) / g->size > 1.e5 ||
            std::abs((left[i] - g->origin) / g->size) > 1.e12)
            stop("Invalid interval");
    NumericMatrix coef(8, n);
    IntegerMatrix ids(8, n);
    const double *src = spectra.begin(), *w = total.begin(), *l = left.begin(), *r = right.begin();
    double *v = coef.begin();
    int *ix = ids.begin();
    const Pool *c = g.get();
    int errors = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 32) num_threads(threads) reduction(+ : errors)
#endif
    for (int i = 0; i < n; ++i) {
        try {
            c->assign(l[i], r[i], src + (size_t)i * m, w[i], ix + 8 * i, v + 8 * i);
        } catch (...) {
            errors++;
        }
    }
    if (errors)
        stop("Cannot allocate the candidate system");
    return List::create(_["keys"] = ids, _["values"] = coef);
}

// [[Rcpp::export]]
List pool_elution(const Eigen::Map<Eigen::MatrixXd> &y, const Eigen::Map<Eigen::MatrixXd> &offset,
                  const Eigen::Map<Eigen::MatrixXd> &p, NumericVector aligned, NumericVector time,
                  IntegerVector point, IntegerVector addr, NumericVector value, double width,
                  double phi, int threads) {
    const int N = y.rows(), M = y.cols(), K = p.rows();
    if (N == 0 || M == 0 || M != p.cols() || offset.cols() != M || offset.rows() != N ||
        aligned.size() != N || time.size() != N || point.size() != K + 1 ||
        addr.size() != value.size() || point[0] != 0 || point[K] != addr.size() || !(phi > 0.) ||
        !(width >= 0.) || threads <= 0)
        stop("Incompatible scan shapes");
    VD w(aligned.begin(), aligned.end()), t(time.begin(), time.end());
    if (!std::is_sorted(w.begin(), w.end()) || !std::is_sorted(t.begin(), t.end()))
        stop("Invalid scan times");
    vector<Span> all(K);
    vector<VI> rows(N);
    for (int j = 0; j < K; ++j) {
        int b = point[j], e = point[j + 1];
        if (b < 0 || b > e || e > value.size())
            stop("Invalid sparse input");
        if (b == e)
            continue;
        auto first = value.begin() + b, last = value.begin() + e;
        for (int t = b; t < e; ++t)
            if (addr[t] < 0 || addr[t] >= N || (t > b && addr[t - 1] >= addr[t]) ||
                !(value[t] >= 0.) || !std::isfinite(value[t]))
                stop("Invalid profile support");
        double cutoff = .01 * (*std::max_element(first, last));
        int i = b, z = e - 1;
        if (cutoff <= 0)
            continue;
        while (i < z && value[i] < cutoff)
            i++;
        while (z > i && value[z] < cutoff)
            z--;
        int l = std::lower_bound(w.begin(), w.end(), w[addr[i]] - width) - w.begin();
        int h = std::lower_bound(w.begin(), w.end(), w[addr[z]] + width) - w.begin();
        if (h <= l)
            continue;
        Span &a = all[j];
        a.lo = l;
        a.h.resize(h - l);
        for (int row = l; row < h; row++)
            rows[row].push_back(j);
        for (int k = b; k < e; k++)
            if (addr[k] >= l && addr[k] < h)
                a.h[addr[k] - l] = value[k];
    }
    int errors = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 32) num_threads(threads) reduction(+ : errors)
#endif
    for (int r = 0; r < N; r++) {
        if (rows[r].empty())
            continue;
        try {
            const auto &use = rows[r];
            const int K = use.size();
            MatrixXd a(M, K);
            VectorXd x(K);
            for (int j = 0; j < K; j++) {
                a.col(j) = p.row(use[j]);
                const Span &v = all[use[j]];
                x[j] = v.h[r - v.lo];
            }
            weighted_scan(y, offset, r, a, x, phi);
            for (int j = 0; j < K; j++) {
                Span &v = all[use[j]];
                v.h[r - v.lo] = x[j];
            }
        } catch (...) {
            errors++;
        }
    }
    if (errors)
        stop("Native scan updates failed");
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) num_threads(threads) reduction(+ : errors)
#endif
    for (int k = 0; k < K; k++)
        if (all[k].lo >= 0) {
            try {
                all[k].project(t);
            } catch (...) {
                errors++;
            }
        }
    if (errors)
        stop("Native log projection failed");
    VI ii, jj;
    VD xx;
    for (int k = 0; k < K; k++)
        for (int j = 0; j < (int)all[k].h.size(); j++)
            if (all[k].h[j] > 0) {
                xx.push_back(all[k].h[j]);
                ii.push_back(all[k].lo + j + 1);
                jj.push_back(k + 1);
            }
    return List::create(_["i"] = ii, _["j"] = jj, _["x"] = xx);
}
