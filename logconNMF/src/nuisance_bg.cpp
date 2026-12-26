// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(openmp)]]
#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "nuisance.h"
#include "boundary.h"

using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {
inline double sx_b_loss(const Eigen::Ref<const VectorXd>& y,
                        const Eigen::Ref<const VectorXd>& mu,
                        const Eigen::Ref<const VectorXd>& prior) {
  double value = 0;
  const int n = y.size();
  const double* yp = y.data();
  const double* mp = mu.data();
  const double* pp = prior.data();
  for (int i = 0; i < n; ++i) {
    const double pr = pp[i];
    if (pr <= 0.0) continue;
    const double m = mp[i], yi = yp[i];
    if (m < 0.0 || (yi > 0.0 && m <= 0.0) || !std::isfinite(m)) return INFINITY;
    double term = m;
    if (yi > 0.0) {
      const double r = (yi - m) / m;
      term = std::abs(r) < 1e-4
        ? 0.5 * m * r * r * (1.0 - r / 3.0 + r * r / 6.0 - r * r * r / 10.0 + r * r * r * r / 15.0)
        : yi * std::log(yi / m) - yi + m;
    }
    value += pr * term;
  }
  return value;
}

// Convex nonnegative Poisson background/spectrum fit with fixed offset means.
// Uses precomputed CSR row-sparsity when B is locally supported (overlapping
// chromatographic profiles or B-splines), eliminating per-iteration SparseMatrix
// allocations while computing the exact same q x q observed-Hessian Newton steps.
static Rcpp::List nuisance_poisson_impl(const Eigen::Map<Eigen::MatrixXd>& B,
 const Eigen::Map<Eigen::MatrixXd>& Y,
 const Eigen::Map<Eigen::MatrixXd>& Signal,
 const Eigen::Map<Eigen::MatrixXd>& Prior,
 const Eigen::Map<Eigen::MatrixXd>& Start,
 int maxit, double tol, int nthreads, bool check_start) {
  const int n = Y.rows(), m = Y.cols(), q = B.cols();
  if (B.rows() != n || Signal.rows() != n || Signal.cols() != m ||
      Prior.rows() != n || !(Prior.cols() == 1 || Prior.cols() == m) ||
      Start.rows() != q || Start.cols() != m || maxit < 1 || nthreads < 1 || tol <= 0)
    Rcpp::stop("Incompatible conditional background inputs.");
  if (!B.allFinite() || !Y.allFinite() || !Signal.allFinite() || !Prior.allFinite() || !Start.allFinite() ||
      B.minCoeff() < 0 || Y.minCoeff() < 0 || Signal.minCoeff() < 0 || Prior.minCoeff() < 0 || Start.minCoeff() < 0)
    Rcpp::stop("Nonnegative finite mean components and weights required.");

  // Precompute CSR row-nonzeros and CSC col-nonzeros once outside OpenMP loop.
  std::vector<int> rptr(n + 1, 0), rcol;
  std::vector<double> rval;
  double sparse_work = 0;
  for (int i = 0; i < n; ++i) {
    int count = 0;
    for (int j = 0; j < q; ++j) if (B(i, j) != 0.0) { ++count; }
    sparse_work += (double)count * count;
  }
  const bool sparse_gram = 4.0 * sparse_work < (double)n * q * q;
  if (sparse_gram) {
    rcol.reserve((size_t)std::sqrt(sparse_work) * 2 + n);
    rval.reserve(rcol.capacity());
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < q; ++j) {
        const double v = B(i, j);
        if (v != 0.0) { rcol.push_back(j); rval.push_back(v); }
      }
      rptr[i + 1] = (int)rcol.size();
    }
  }
  // Column-wise CSR/CSC for fast boundary_identity without scanning zeros
  std::vector<int> cptr(q + 1, 0), crow;
  std::vector<double> cval;
  if (sparse_gram) {
    crow.reserve(rcol.size()); cval.reserve(rval.size());
    for (int j = 0; j < q; ++j) {
      for (int i = 0; i < n; ++i) {
        const double v = B(i, j);
        if (v != 0.0) { crow.push_back(i); cval.push_back(v); }
      }
      cptr[j + 1] = (int)crow.size();
    }
  }

  auto mul_B = [&](const VectorXd& v, VectorXd& out) {
    if (sparse_gram) {
      double* op = out.data(); const double* vp = v.data();
      for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int k = rptr[i]; k < rptr[i + 1]; ++k) s += rval[k] * vp[rcol[k]];
        op[i] = s;
      }
    } else {
      out.noalias() = B * v;
    }
  };
  auto mul_Bt = [&](const VectorXd& v, VectorXd& out) {
    if (sparse_gram) {
      out.setZero();
      double* op = out.data(); const double* vp = v.data();
      for (int i = 0; i < n; ++i) {
        const double vi = vp[i];
        if (vi == 0.0) continue;
        for (int k = rptr[i]; k < rptr[i + 1]; ++k) op[rcol[k]] += rval[k] * vi;
      }
    } else {
      out.noalias() = B.transpose() * v;
    }
  };
  auto boundary_prune = [&](const VectorXd& y, const VectorXd& prior,
                            VectorXd& beta, VectorXd& eta) {
    if (!sparse_gram) {
      const VectorXd lower = VectorXd::Zero(q);
      logcon::boundary_identity(B, y, prior, beta, eta, lower, 1, true);
      return;
    }
    const double* yp = y.data(); const double* pp = prior.data();
    double* ep = eta.data();
    for (int j = 0; j < q; ++j) {
      const double coef = beta[j];
      if (coef <= 0.0) continue;
      double score = 0.0, chg = 0.0; bool feasible = true;
      for (int k = cptr[j]; k < cptr[j + 1]; ++k) {
        const int i = crow[k]; const double x = cval[k];
        double next = ep[i] - x * coef;
        if (!std::isfinite(next)) { feasible = false; break; }
        if (next < 0.0) next = 0.0;
        const double w = pp[i]; if (w == 0.0) continue;
        const double yi = yp[i];
        if ((yi > 0.0 && next <= 0.0) || ep[i] < 0.0) { feasible = false; break; }
        score += w * x * (yi == 0.0 ? 1.0 : 1.0 - yi / next);
        chg -= w * x * coef;
        if (yi > 0.0) chg -= w * yi * std::log1p(-x * coef / ep[i]);
      }
      if (feasible && score >= 0.0 && std::isfinite(chg) && chg <= 0.0) {
        beta[j] = 0.0;
        for (int k = cptr[j]; k < cptr[j + 1]; ++k) {
          const int i = crow[k];
          ep[i] = std::max(0.0, ep[i] - cval[k] * coef);
        }
      }
    }
  };

  MatrixXd coefficients = Start, background(n, m);
  VectorXd iterations = VectorXd::Zero(m), kkt = VectorXd::Zero(m);
  const std::vector<char> all_bounded(q, 1);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 2) num_threads(nthreads) if(nthreads > 1 && m > 1)
#endif
  for (int channel = 0; channel < m; ++channel) {
    VectorXd y = Y.col(channel), signal = Signal.col(channel);
    VectorXd prior = Prior.col(Prior.cols() == 1 ? 0 : channel), a = Start.col(channel);
    VectorXd gradient_scale(q);
    mul_Bt(prior, gradient_scale);
    for (int j = 0; j < q; ++j) gradient_scale[j] = std::max(1.0, gradient_scale[j]);

    VectorXd ba(n), mu(n), score(n), gradient(q), w(n), dmu(n), next(q), pred(n);
    MatrixXd G(q, q);
    mul_B(a, ba);
    mu = signal + ba;
    double old = sx_b_loss(y, mu, prior);
    if (!std::isfinite(old)) {
      const double mean = prior.sum() > 0 ? prior.dot(y) / prior.sum() : 0;
      a.array() += std::max(1e-8, mean * 0.01);
      mul_B(a, ba); mu = signal + ba;
      old = sx_b_loss(y, mu, prior);
    }

    const double eps_m = std::numeric_limits<double>::epsilon();
    if (check_start) {
      const double* yp = y.data(); const double* mp = mu.data(); const double* pp = prior.data();
      double* sp = score.data();
      for (int i = 0; i < n; ++i) sp[i] = pp[i] * (1.0 - yp[i] / std::max(mp[i], eps_m));
      mul_Bt(score, gradient);
      double initial_residual = 0, output_residual = 0, output_scale = 1;
      for (int j = 0; j < q; ++j) {
        const double r = a[j] > 0 ? std::abs(gradient[j]) : std::max(0.0, -gradient[j]);
        initial_residual = std::max(initial_residual, r / gradient_scale[j]);
        output_residual = std::max(output_residual, r);
        output_scale = std::max(output_scale, gradient_scale[j]);
      }
      if (initial_residual < tol) {
        coefficients.col(channel) = a; background.col(channel) = ba;
        kkt[channel] = output_residual / output_scale;
        continue;
      }
    }

    for (int iter = 0; iter < maxit; ++iter) {
      iterations[channel] = iter + 1;
      const double* yp = y.data(); const double* mp = mu.data(); const double* pp = prior.data();
      double* wp = w.data(); double* sp = score.data();
      for (int i = 0; i < n; ++i) {
        const double mean = std::max(mp[i], eps_m);
        const double yi = yp[i], pri = pp[i];
        wp[i] = yi > 0.0 ? pri * (yi / mean) / mean : 0.0;
        sp[i] = pri * (1.0 - yi / mean);
      }
      if (sparse_gram) {
        G.setZero(); gradient.setZero();
        double* gp = gradient.data();
        for (int i = 0; i < n; ++i) {
          const int rs = rptr[i], re = rptr[i + 1];
          if (rs == re) continue;
          const double si = sp[i], wi = wp[i];
          if (si != 0.0) {
            for (int k = rs; k < re; ++k) gp[rcol[k]] += rval[k] * si;
          }
          if (wi > 0.0) {
            for (int k1 = rs; k1 < re; ++k1) {
              const int u = rcol[k1]; const double wv = wi * rval[k1];
              for (int k2 = k1; k2 < re; ++k2) G(u, rcol[k2]) += wv * rval[k2];
            }
          }
        }
        for (int u = 0; u < q; ++u)
          for (int v = u + 1; v < q; ++v) G(v, u) = G(u, v);
      } else {
        MatrixXd BW = B.array().colwise() * w.array();
        G.noalias() = B.transpose() * BW;
        gradient.noalias() = B.transpose() * score;
      }
      VectorXd h = G * a - gradient;
      VectorXd proposal = logcon::nuisance_qp(G, h, all_bounded, iter > 0, iter > 0 ? &a : nullptr);
      bool accepted = false;
      for (int attempt = 0; attempt < 2 && !accepted; ++attempt) {
        if (attempt) {
          for (int j = 0; j < q; ++j)
            proposal[j] = G(j, j) > 0 ? std::max(0.0, a[j] - gradient[j] / G(j, j)) : a[j];
        }
        const VectorXd step = proposal - a;
        mul_B(step, dmu);
        double fraction = 1.0;
        for (int half = 0; half < 35; ++half) {
          next = a + fraction * step;
          pred = mu + fraction * dmu;
          const double value = sx_b_loss(y, pred, prior);
          if (std::isfinite(value) && value <= old + 1e-12 * std::max(1.0, std::abs(old))) {
            accepted = true; old = value; break;
          }
          fraction *= 0.5;
        }
      }
      if (!accepted) break;
      a = next; mu = pred;
      boundary_prune(y, prior, a, mu);
      mul_B(a, ba); mu = signal + ba;
      old = sx_b_loss(y, mu, prior);

      mp = mu.data();
      for (int i = 0; i < n; ++i) sp[i] = pp[i] * (1.0 - yp[i] / std::max(mp[i], eps_m));
      mul_Bt(score, gradient);
      double residual = 0;
      for (int j = 0; j < q; ++j) {
        residual = std::max(residual,
          (a[j] > 0 ? std::abs(gradient[j]) : std::max(0.0, -gradient[j])) / gradient_scale[j]);
      }
      if (residual < tol) break;
    }

    const double* yp = y.data(); const double* mp = mu.data(); const double* pp = prior.data();
    double* sp = score.data();
    for (int i = 0; i < n; ++i) sp[i] = pp[i] * (1.0 - yp[i] / std::max(mp[i], eps_m));
    mul_Bt(score, gradient);
    double residual = 0, scale = 1;
    for (int j = 0; j < q; ++j) {
      scale = std::max(scale, gradient_scale[j]);
      residual = std::max(residual, a[j] > 0 ? std::abs(gradient[j]) : std::max(0.0, -gradient[j]));
    }
    mul_B(a, ba);
    coefficients.col(channel) = a; background.col(channel) = ba; kkt[channel] = residual / scale;
  }
  return Rcpp::List::create(Rcpp::Named("coefficients") = coefficients,
    Rcpp::Named("background") = background,
    Rcpp::Named("iterations") = iterations, Rcpp::Named("kkt") = kkt);
}
} // namespace

// [[Rcpp::export]]
Rcpp::List nuisance_poisson_cpp(const Eigen::Map<Eigen::MatrixXd>& B, const Eigen::Map<Eigen::MatrixXd>& Y,
 const Eigen::Map<Eigen::MatrixXd>& Signal, const Eigen::Map<Eigen::MatrixXd>& Prior,
 const Eigen::Map<Eigen::MatrixXd>& Start, int maxit = 60, double tol = 1e-8, int nthreads = 4) {
  return nuisance_poisson_impl(B, Y, Signal, Prior, Start, maxit, tol, nthreads, false);
}

// [[Rcpp::export]]
Rcpp::List nuisance_poisson_checked_cpp(const Eigen::Map<Eigen::MatrixXd>& B, const Eigen::Map<Eigen::MatrixXd>& Y,
 const Eigen::Map<Eigen::MatrixXd>& Signal, const Eigen::Map<Eigen::MatrixXd>& Prior,
 const Eigen::Map<Eigen::MatrixXd>& Start, int maxit = 60, double tol = 1e-8, int nthreads = 4) {
  return nuisance_poisson_impl(B, Y, Signal, Prior, Start, maxit, tol, nthreads, true);
}

// [[Rcpp::export]]
Rcpp::List nuisance_gaussian_cpp(const Eigen::Map<Eigen::MatrixXd>& B, const Eigen::Map<Eigen::MatrixXd>& Y,
 const Eigen::Map<Eigen::MatrixXd>& Signal, const Eigen::Map<Eigen::MatrixXd>& W,
 const Eigen::Map<Eigen::MatrixXd>& Start, Rcpp::LogicalVector constrained, int nthreads = 1) {
  const int n = Y.rows(), m = Y.cols(), q = B.cols();
  if (B.rows() != n || Signal.rows() != n || Signal.cols() != m || W.rows() != n ||
      !(W.cols() == 1 || W.cols() == m) || Start.rows() != q || Start.cols() != m ||
      constrained.size() != q || nthreads < 1 || !B.allFinite() || !Y.allFinite() ||
      !Signal.allFinite() || !W.allFinite() || W.minCoeff() < 0)
    Rcpp::stop("Invalid Gaussian nuisance inputs.");
  std::vector<char> bound(q);
  for (int j = 0; j < q; ++j) bound[j] = constrained[j];
  MatrixXd coefficients = Start, contribution(n, m);
  VectorXd kkt = VectorXd::Zero(m);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 2) num_threads(nthreads) if(nthreads > 1 && m > 1)
#endif
  for (int c = 0; c < m; ++c) {
    MatrixXd BW = B.array().colwise() * W.col(W.cols() == 1 ? 0 : c).array();
    MatrixXd H = B.transpose() * BW;
    VectorXd h = BW.transpose() * (Y.col(c) - Signal.col(c));
    VectorXd a = logcon::nuisance_qp(H, h, bound), g = H * a - h;
    double residual = 0, scale = std::max(1.0, h.lpNorm<Eigen::Infinity>());
    for (int j = 0; j < q; ++j) residual = std::max(residual, bound[j] && a[j] == 0 ? std::max(0.0, -g[j]) : std::abs(g[j]));
    coefficients.col(c) = a; contribution.col(c) = B * a; kkt[c] = residual / scale;
  }
  return Rcpp::List::create(Rcpp::Named("coefficients") = coefficients,
    Rcpp::Named("background") = contribution,
    Rcpp::Named("iterations") = Rcpp::IntegerVector(m, 1), Rcpp::Named("kkt") = kkt);
}
