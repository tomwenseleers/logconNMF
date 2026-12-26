#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include "scalar_families.h"
#include "nuisance.h"
#include <vector>
#include <cmath>
#include <algorithm>
using namespace Rcpp;
using namespace logconScalar;

namespace {
double mean_mle(const std::vector<double>& y, const std::vector<double>& w,
                int f, double phi, double censor) {
  double total = 0, mass = 0, maximum = 0;
  for (size_t i = 0; i < y.size(); ++i) if (w[i] > 0) {
    total += w[i] * y[i]; mass += w[i]; maximum = std::max(maximum, y[i]);
  }
  if (!mass || !maximum) return 0;
  if (f == 5 && phi == 1) return total / mass;
  if (f == 4 && std::all_of(y.begin(), y.end(), [](double x) { return x > 0; })) return total / mass;
  auto score = [&](double mu) {
    double g = 0;
    for (size_t i = 0; i < y.size(); ++i) if (w[i] > 0)
      g += w[i] * derivatives(y[i], mu, f, phi, 1, censor).gradient;
    return g;
  };
  double lo = 0, hi = std::max({1., maximum, phi}), b = std::max(1e-12, total / mass);
  for (int it = 0; it < 100 && score(hi) < 0; ++it) hi *= 2;
  b = std::min(b, hi);
  for (int it = 0; it < 80; ++it) {
    double g = 0, h = 0;
    for (size_t i = 0; i < y.size(); ++i) if (w[i] > 0) {
      const Terms d = derivatives(y[i], std::max(b, 1e-300), f, phi, 1, censor);
      g += w[i] * d.gradient; h += w[i] * std::max(0., d.information);
    }
    if (g > 0) hi = b; else lo = b;
    double next = h > 0 ? b - g / h : .5 * (lo + hi);
    if (!std::isfinite(next) || next <= lo || next >= hi) next = .5 * (lo + hi);
    if (hi - lo <= 1e-11 * std::max(1., b)) return .5 * (lo + hi);
    if (std::abs(g) <= 1e-11 * mass / std::max(1., b)) return b;
    b = next;
  }
  return b;
}
double saturated(double y, int f, double phi, double censor) {
  if (y == 0) return 0;
  if (f == 4 || (f == 5 && phi == 1)) return y;
  return mean_mle({y}, {1}, f, phi, censor);
}
void parameters(int f, double phi, double censor) {
  if (f < 4 || f > 6 || !std::isfinite(phi) || phi <= 0 || !std::isfinite(censor) || censor < 0 ||
      (f == 5 && phi < 1)) stop("Invalid scalar family parameters.");
}
void response(double y, int f, double censor) {
  if (!std::isfinite(y) || y < 0 || (f == 5 && std::abs(y - std::round(y)) > 1e-7) ||
      (f != 5 && (y == 0 ? censor == 0 : y < censor))) stop("Response outside the scalar family domain.");
}
} // namespace

// [[Rcpp::export]]
NumericMatrix logcon_scalar_terms_cpp(NumericVector y, NumericVector mu, int family,
                                      double phi, double censor, bool deviance = false) {
  parameters(family, phi, censor);
  if (y.size() != mu.size()) stop("Response and mean lengths differ.");
  NumericMatrix out(y.size(), deviance ? 4 : 3);
  for (R_xlen_t i = 0; i < y.size(); ++i) {
    response(y[i], family, censor);
    const Terms t = terms(y[i], mu[i], family, phi, 1, censor);
    const Terms d = derivatives(y[i], std::max(mu[i], tiny), family, phi, 1, censor);
    out(i, 0) = -t.loss; out(i, 1) = d.gradient;
    out(i, 2) = std::max({1e-20, d.information, y[i] == 0 ? 1 / (phi * std::max(mu[i], tiny)) : 0.});
    if (deviance) out(i, 3) = std::max(0., 2 * (t.loss - terms(y[i],
      saturated(y[i], family, phi, censor), family, phi, 1, censor).loss));
  }
  return out;
}

// Fast damped nonnegative IRLS for small-L PSF kernel estimation (L <= 129)
// with optional adaptive-ridge shrinkage toward a prior kernel estimate.
// Supports all 8 identity-link noise families (0..7).
// [[Rcpp::export]]
NumericVector slcn_kernel_fit_cpp(const Eigen::Map<Eigen::MatrixXd>& X,
                                  const Eigen::Map<Eigen::VectorXd>& y,
                                  const Eigen::Map<Eigen::VectorXd>& offset,
                                  const Eigen::Map<Eigen::VectorXd>& wt,
                                  const Eigen::Map<Eigen::VectorXd>& start,
                                  const Eigen::Map<Eigen::VectorXd>& prior_mean,
                                  const Eigen::Map<Eigen::VectorXd>& ridge_pen,
                                  bool has_prior,
                                  int family, double phi, double theta, double censor,
                                  int maxit = 40, double tol = 1e-7) {
  using Eigen::MatrixXd; using Eigen::VectorXd;
  const int n = X.rows(), L = X.cols();
  VectorXd beta = start.cwiseMax(0.0);
  if (!beta.allFinite() || beta.sum() <= 0.0) beta = VectorXd::Constant(L, 1.0 / std::max(1, L));
  const std::vector<char> bounded(L, 1);

  auto eval_loss = [&](const VectorXd& b) -> double {
    VectorXd mu = offset + X * b;
    long double val = 0.0;
    for (int i = 0; i < n; ++i) {
      if (wt[i] <= 0.0) continue;
      const double li = terms(y[i], mu[i], family, phi, theta, censor).loss;
      if (!std::isfinite(li)) return R_PosInf;
      val += wt[i] * li;
    }
    if (has_prior) {
      for (int j = 0; j < L; ++j) {
        const double d = b[j] - prior_mean[j];
        val += 0.5 * ridge_pen[j] * d * d;
      }
    } else {
      for (int j = 0; j < L; ++j) val += 0.5 * ridge_pen[j] * b[j] * b[j];
    }
    return (double)val;
  };

  VectorXd mu = offset + X * beta;
  double cur_loss = eval_loss(beta);
  if (!std::isfinite(cur_loss)) {
    beta.array() += 1e-4;
    mu = offset + X * beta;
    cur_loss = eval_loss(beta);
  }
  VectorXd g_vec(n), w_vec(n);
  for (int iter = 0; iter < maxit; ++iter) {
    for (int i = 0; i < n; ++i) {
      if (wt[i] <= 0.0) { g_vec[i] = 0.0; w_vec[i] = 0.0; continue; }
      const double mi = std::max(mu[i], 1e-12);
      const Terms d = derivatives_only(y[i], mi, family, phi, theta, censor);
      g_vec[i] = wt[i] * d.gradient;
      w_vec[i] = wt[i] * std::max(1e-16, d.information);
    }
    MatrixXd XW = X.array().colwise() * w_vec.array();
    MatrixXd G = X.transpose() * XW;
    VectorXd grad = X.transpose() * g_vec;
    for (int j = 0; j < L; ++j) {
      const double pj = ridge_pen[j];
      const double jitter = std::max(1e-30, std::abs(G(j, j)) * 1e-12);
      G(j, j) += pj + jitter;
      grad[j] += pj * (has_prior ? (beta[j] - prior_mean[j]) : beta[j]);
    }
    VectorXd rhs = G * beta - grad;
    VectorXd prop = logcon::nuisance_qp(G, rhs, bounded, iter > 0, iter > 0 ? &beta : nullptr);
    if (!prop.allFinite()) break;
    VectorXd step = prop - beta;
    if (step.norm() <= tol * std::max(1.0, beta.norm())) break;
    double alpha = 1.0; bool ok = false;
    for (int half = 0; half < 25; ++half) {
      VectorXd cand = (beta + alpha * step).cwiseMax(0.0);
      const double cand_loss = eval_loss(cand);
      if (std::isfinite(cand_loss) && cand_loss <= cur_loss + 1e-10 * std::max(1.0, std::abs(cur_loss))) {
        const double rel = (cand - beta).norm() / std::max(1.0, beta.norm());
        beta = cand; cur_loss = cand_loss; mu = offset + X * beta; ok = true;
        if (rel < tol) iter = maxit;
        break;
      }
      alpha *= 0.5;
    }
    if (!ok) break;
  }
  NumericVector out(L);
  for (int j = 0; j < L; ++j) out[j] = beta[j];
  return out;
}
