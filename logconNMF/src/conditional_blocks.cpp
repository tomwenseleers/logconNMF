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
