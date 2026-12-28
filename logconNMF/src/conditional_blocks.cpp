#include <Rcpp.h>
#include "count_profile.h"
#include "spectral_coordinate.h"
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;
using logcon_counts::Vec;
using logcon_counts::Window;
namespace {
struct View {
    double *ptr;
    int rows, cols;
    explicit View(NumericMatrix x) : ptr(REAL(x)), rows(x.nrow()), cols(x.ncol()) {}
    double &operator()(int i, int j) const { return ptr[i + (size_t)rows * j]; }
};
Window window(View y, View o) {
    if (y.rows != o.rows || y.cols != o.cols)
        stop("Incompatible original-ion window.");
    Window w(y.rows, y.cols);
    for (int i = 0; i < y.rows; ++i)
        for (int j = 0; j < y.cols; ++j) {
            size_t k = (size_t)i * y.cols + j;
            w.y[k] = y(i, j);
            w.o[k] = o(i, j);
        }
    return w;
}
Vec values(NumericVector v) {
    return Vec(v.begin(), v.end());
}
} // namespace
// [[Rcpp::export]]
NumericVector cc_log_shape(NumericVector time, NumericVector h) {
    if (time.size() != h.size())
        stop("Unequal time and profile lengths.");
    return wrap(logcon_counts::shape(values(time), values(h)));
}
// [[Rcpp::export]]
IntegerVector cc_matrix_faces(NumericVector time, NumericMatrix h, bool validate = false) {
    const Vec t = values(time);
    IntegerVector result(h.ncol());
    if ((int)t.size() != h.nrow())
        stop("Unequal time and profile lengths.");
    for (int j = 0; j < h.ncol(); ++j) {
        Vec x(REAL(h) + (size_t)j * h.nrow(), REAL(h) + (size_t)(j + 1) * h.nrow());
        double err;
        result[j] = logcon_counts::face(t, x, &err);
        if (validate && err > 1e-6)
            stop("Nonconcave fitted profile on native scan coordinates.");
    }
    return result;
}
// [[Rcpp::export]]
NumericVector cc_local_profile(NumericVector t, NumericMatrix y, NumericMatrix o, NumericVector p,
                               NumericVector h, double phi, double price, bool scale_only = false) {
    Window w = window(View(y), View(o));
    if (t.size() != w.n || h.size() != w.n || p.size() != w.m)
        stop("Incompatible profile window.");
    double delta = 0;
    return wrap(scale_only ? w.rescale(values(p), values(h))
                           : w.update(values(t), values(p), values(h), phi, price, delta));
}
// [[Rcpp::export]]
NumericVector cc_local_spectrum(NumericMatrix y, NumericMatrix o, NumericVector h,
                                NumericVector old, double price, int threads = 1) {
    const int n = y.nrow(), m = y.ncol();
    if (y.nrow() != o.nrow() || y.ncol() != o.ncol() || h.size() != n || old.size() != m ||
        threads < 1)
        stop("Incompatible spectrum window.");
    const double *yp = REAL(y), *op = REAL(o), *hp = REAL(h), *pr = REAL(old);
    NumericVector result(m);
    double *out = REAL(result), total = std::accumulate(h.begin(), h.end(), 0.);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)                                                          \
    num_threads(threads) if (threads > 1 && (double)n * m > 50000)
#endif
    for (int j = 0; j < m; ++j) {
        size_t i = (size_t)n * j;
        out[j] = logcon_counts::solve_ion(yp + i, op + i, hp, n, total, pr[j], price, false).value;
    }
    return result;
}
// [[Rcpp::export]]
double cc_deviance(NumericMatrix y, NumericMatrix mu, double phi) {
    if (y.nrow() != mu.nrow() || y.ncol() != mu.ncol() || !(phi > 0))
        stop("Invalid count deviance dimensions or dispersion.");
    double total = 0;
    for (R_xlen_t i = 0; i < y.size(); ++i) {
        double v = y[i], m = mu[i];
        total += (v > 0 ? v * std::log(v / m) : 0) - v + m;
    }
    return 2 * total / phi;
}
namespace {
inline double count_loss_change(double y, double mu, double old) {
    const double change = mu - old;
    if (y == 0.0 || change == 0.0)
        return change;
    const double relative = change / old;
    const double log_ratio =
        std::abs(relative) < 0.5 ? std::log1p(relative) : std::log(mu) - std::log(old);
    return change - y * log_ratio;
}
} // namespace
// Change in original-channel Poisson or quasi-Poisson deviance on a local window.
// Compute the log ratio stably without materializing a ratio or logarithm matrix.
// [[Rcpp::export]]
double cc_diff(NumericMatrix y, NumericMatrix mu, NumericMatrix old, double phi) {
    if (y.nrow() != mu.nrow() || y.ncol() != mu.ncol() || old.nrow() != mu.nrow() ||
        old.ncol() != mu.ncol() || !(phi > 0))
        stop("Incompatible local count-deviance matrices or dispersion.");
    long double total = 0;
    for (R_xlen_t i = 0; i < y.size(); ++i)
        total += count_loss_change(y[i], mu[i], old[i]);
    return (2 / phi) * static_cast<double>(total);
}
// Extract the enclosing native scan interval for one local factor update.
// Only its observed counts, focal profiles and offsets are materialized.
// [[Rcpp::export]]
void cc_write_block(NumericMatrix dest, IntegerVector rows, IntegerVector columns,
                    NumericMatrix block) {
    if (rows.size() != block.nrow() || columns.size() != block.ncol())
        stop("Invalid update dimensions.");
    for (int i : rows)
        if (i < 1 || i > dest.nrow())
            stop("Scan index outside the local update.");
    for (int j : columns)
        if (j < 1 || j > dest.ncol())
            stop("Channel or component index outside the local update.");
    for (int j = 0; j < block.ncol(); ++j)
        for (int i = 0; i < block.nrow(); ++i)
            dest(rows[i] - 1, columns[j] - 1) = block(i, j);
}

// A trial owns its updates. Build only the active ion columns for a profile
// and only the rows with positive signal for a spectral regression.
// [[Rcpp::export]]
List cc_profile_block(List b, NumericMatrix v, NumericMatrix p, NumericMatrix m, double price,
                      IntegerVector order, bool only_present) {
    NumericMatrix y = b["y"], off = b["off"];
    NumericVector time = b["t"];
    const int n = y.nrow(), channels = y.ncol(), k = v.ncol();
    if (time.size() != n || v.nrow() != n || p.nrow() != k || p.ncol() != channels ||
        m.nrow() != n || m.ncol() != channels || off.nrow() != n || off.ncol() != channels)
        stop("Incompatible local profile matrices.");
    const double phi = as<double>(b["phi"]);
    const Vec t = values(time);
    v = clone(v);
    m = clone(m);
    for (int id : order) {
        if (id < 1 || id > k)
            stop("Invalid profile index.");
        const int j = id - 1;
        Vec h(v.begin() + (size_t)n * j, v.begin() + (size_t)n * (j + 1)), q;
        if (only_present && std::none_of(h.begin(), h.end(), [](double x) { return x > 0; }))
            continue;
        std::vector<int> ion;
        for (int a = 0; a < channels; ++a)
            if (p(j, a) > 0) {
                ion.push_back(a);
                q.push_back(p(j, a));
            }
        if (ion.empty())
            continue;
        Window w(n, ion.size());
        for (int a = 0; a < w.m; ++a)
            for (int i = 0; i < n; ++i) {
                size_t z = (size_t)i * w.m + a;
                w.y[z] = y(i, ion[a]);
                w.o[z] = std::max(m(i, ion[a]) - h[i] * q[a], off(i, ion[a]));
            }
        double delta = 0;
        h = w.update(t, q, h, phi, price, delta);
        for (int i = 0; i < n; ++i)
            v(i, j) = h[i];
        for (int a = 0; a < w.m; ++a)
            for (int i = 0; i < n; ++i)
                m(i, ion[a]) = w.o[(size_t)i * w.m + a] + h[i] * q[a];
    }
    return List::create(_["v"] = v, _["m"] = m);
}

// [[Rcpp::export]]
List cc_spectrum_block(List bs, List vs, NumericMatrix p, List ms, double price,
                       IntegerVector order, int threads) {
    const int k = p.nrow(), channels = p.ncol(), ns = bs.size();
    if (ns != vs.size() || ns != ms.size() || threads < 1)
        stop("Incompatible local spectrum lists.");
    vs = clone(vs);
    ms = clone(ms);
    p = clone(p);
    struct Block {
        NumericMatrix y, off, h, mu;
        double phi;
        Block(List b, NumericMatrix h, NumericMatrix mu)
            : y(b["y"]), off(b["off"]), h(h), mu(mu), phi(as<double>(b["phi"])) {}
    };
    std::vector<Block> blocks;
    for (int s = 0; s < ns; ++s) {
        blocks.emplace_back(as<List>(bs[s]), as<NumericMatrix>(vs[s]), as<NumericMatrix>(ms[s]));
        const auto &b = blocks.back();
        const int n = b.h.nrow();
        if (b.h.ncol() != k || b.y.nrow() != n || b.off.nrow() != n || b.mu.nrow() != n ||
            b.y.ncol() != channels || b.off.ncol() != channels || b.mu.ncol() != channels)
            stop("Incompatible local spectrum matrices.");
        vs[s] = b.h;
        ms[s] = b.mu;
    }
    for (int id : order) {
        if (id < 1 || id > k)
            stop("Invalid spectrum index.");
        int j = id - 1;
        // Preserve sample and scan order in the pooled quasi-Poisson update.
        std::vector<std::pair<int, int>> rows;
        for (int s = 0; s < ns; ++s)
            for (int i = 0; i < blocks[s].h.nrow(); ++i)
                if (blocks[s].h(i, j) > 0)
                    rows.emplace_back(s, i);
        int n = rows.size();
        if (!n) {
            for (int a = 0; a < channels; ++a)
                p(j, a) = 0;
            continue;
        }
        NumericMatrix y(no_init(n, channels)), o(no_init(n, channels));
        NumericVector h(no_init(n)), old = p(j, _);
        for (int a = 0; a < channels; ++a)
            for (int i = 0; i < n; ++i) {
                const auto &b = blocks[rows[i].first];
                const int r = rows[i].second;
                if (!a)
                    h[i] = b.h(r, j) / b.phi;
                y(i, a) = b.y(r, a) / b.phi;
                o(i, a) = std::max(b.mu(r, a) - b.h(r, j) * old[a], b.off(r, a)) / b.phi;
            }
        NumericVector q = cc_local_spectrum(y, o, h, old, price, threads);
        const double size = std::accumulate(q.begin(), q.end(), 0.L);
        for (int a = 0; a < channels; ++a) {
            for (int i = 0; i < n; ++i) {
                auto &b = blocks[rows[i].first];
                const int r = rows[i].second;
                b.mu(r, a) = o(i, a) * b.phi + b.h(r, j) * q[a];
            }
            p(j, a) = q[a] / std::max(size, 1e-100);
        }
        for (const auto &row : rows)
            blocks[row.first].h(row.second, j) *= size;
    }
    return List::create(_["v"] = vs, _["p"] = p, _["m"] = ms);
}
