// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(openmp)]]
#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "boundary.h"

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::SparseMatrix;

namespace {

inline double pois_dev_col(const VectorXd& y, const VectorXd& mu, const VectorXd& w) {
  const int n = y.size();
  double dev = 0.0;
  const double* yp = y.data();
  const double* mp = mu.data();
  const double* wp = w.data();
  for (int i = 0; i < n; ++i) {
    const double wi = wp[i];
    if (wi <= 0.0) continue;
    const double mi = mp[i], yi = yp[i];
    if (mi < 0.0 || (yi > 0.0 && mi <= 0.0) || !std::isfinite(mi)) return INFINITY;
    if (yi > 0.0) dev += wi * 2.0 * (yi * std::log(yi / mi) - yi + mi);
    else dev += wi * 2.0 * mi;
  }
  return dev;
}

inline double ridge_pen_val(const VectorXd& b, const VectorXd& pen) {
  double s = 0.0;
  for (int j = 0; j < b.size(); ++j) {
    if (b[j] != 0.0 && pen[j] > 0.0) {
      if (!std::isfinite(pen[j])) return INFINITY;
      s += pen[j] * b[j] * b[j];
    }
  }
  return s;
}

inline VectorXd cg_solve_normal(const SparseMatrix<double>& X,
                                const VectorXd& w,
                                const VectorXd& d,
                                const VectorXd& rhs,
                                const VectorXd& x0,
                                int max_cg,
                                double cg_tol) {
  const int p = X.cols();
  VectorXd diag(p);
  for (int j = 0; j < p; ++j) {
    double s = d[j];
    for (SparseMatrix<double>::InnerIterator it(X, j); it; ++it)
      s += w[it.row()] * it.value() * it.value();
    diag[j] = std::max(1e-14, s);
  }
  VectorXd inv_diag = diag.cwiseInverse();
  auto apply_A = [&](const VectorXd& v) -> VectorXd {
    VectorXd Xv = (X * v).cwiseProduct(w);
    return (X.transpose() * Xv) + d.cwiseProduct(v);
  };
  VectorXd x = x0;
  VectorXd r = rhs - apply_A(x);
  const double rhs_norm = std::max(1.0, rhs.norm());
  if (r.norm() <= cg_tol * rhs_norm) return x;
  VectorXd z = inv_diag.cwiseProduct(r);
  VectorXd pvec = z;
  double rz = r.dot(z);
  for (int it = 0; it < max_cg; ++it) {
    VectorXd Ap = apply_A(pvec);
    double pAp = pvec.dot(Ap);
    if (pAp <= 1e-30 || !std::isfinite(pAp)) break;
    double alpha = rz / pAp;
    x += alpha * pvec;
    r -= alpha * Ap;
    if (r.norm() <= cg_tol * rhs_norm) break;
    z = inv_diag.cwiseProduct(r);
    double rz_new = r.dot(z);
    if (rz <= 1e-30) break;
    pvec = z + (rz_new / rz) * pvec;
    rz = rz_new;
  }
  return x;
}

inline SparseMatrix<double> subset_cols(const SparseMatrix<double>& X, const std::vector<int>& cols) {
  const int n = X.rows(), k = (int)cols.size();
  std::vector<Eigen::Triplet<double>> trips;
  size_t est = 0;
  for (int j : cols) est += X.outerIndexPtr()[j + 1] - X.outerIndexPtr()[j];
  trips.reserve(est);
  for (int a = 0; a < k; ++a) {
    const int j = cols[a];
    for (SparseMatrix<double>::InnerIterator it(X, j); it; ++it)
      trips.emplace_back(it.row(), a, it.value());
  }
  SparseMatrix<double> sub(n, k);
  sub.setFromTriplets(trips.begin(), trips.end());
  sub.makeCompressed();
  return sub;
}

} // namespace

// OpenMP grouped nonnegative adaptive-ridge Poisson initializer for banded sparse PSF designs.
// Reuses symbolic SimplicialLLT pattern per channel whenever the active subset is unchanged,
// and supports matrix-free diagonally preconditioned CG when use_cg = true.
// [[Rcpp::export]]
Rcpp::List slcn_banded_init_cpp(const Eigen::Map<Eigen::SparseMatrix<double>>& X_in,
                                const Eigen::Map<Eigen::MatrixXd>& Y,
                                const Eigen::Map<Eigen::MatrixXd>& W,
                                const Eigen::Map<Eigen::MatrixXd>& O,
                                const Rcpp::IntegerVector& always_idx,
                                double lambda,
                                int group_maxit = 2,
                                int maxit = 25,
                                bool relaxed = true,
                                bool use_cg = false,
                                double thresh = 1e-5,
                                double tol = 1e-6,
                                int nthreads = 1,
                                Rcpp::Nullable<Rcpp::NumericMatrix> start_in = R_NilValue) {
  const int n = X_in.rows(), p = X_in.cols(), m = Y.cols();
  if (Y.rows() != n || W.rows() != n || !(W.cols() == 1 || W.cols() == m) ||
      O.rows() != n || !(O.cols() == 1 || O.cols() == m))
    Rcpp::stop("Incompatible dimensions in slcn_banded_init_cpp.");

  SparseMatrix<double> X = X_in;
  X.makeCompressed();

  std::vector<char> fixed(p, 0);
  for (int idx : always_idx) {
    if (idx >= 1 && idx <= p) fixed[idx - 1] = 1;
  }

  MatrixXd B = MatrixXd::Zero(p, m);
  bool has_ext_start = false;
  if (start_in.isNotNull()) {
    Rcpp::NumericMatrix sm(start_in);
    if (sm.nrow() == p && sm.ncol() == m) {
      for (int c = 0; c < m; ++c)
        for (int j = 0; j < p; ++j) B(j, c) = std::max(0.0, sm(j, c));
      has_ext_start = true;
    }
  }

  std::vector<int> vars;
  vars.reserve(p);
  for (int j = 0; j < p; ++j) {
    if (X.outerIndexPtr()[j + 1] <= X.outerIndexPtr()[j]) continue;
    if (!has_ext_start || fixed[j] || B.row(j).maxCoeff() > 0.0) vars.push_back(j);
  }

  const int nt = std::max(1, nthreads);
  const double eps = std::numeric_limits<double>::epsilon();
  const int eff_group_maxit = (m > 1) ? std::max(1, group_maxit) : 1;

  auto run_pass = [&](double lam_pass, bool hard_thresh, bool have_start) {
    const int q = (int)vars.size();
    if (!q) return;
    SparseMatrix<double> Xs = subset_cols(X, vars);
    SparseMatrix<double> Xst = Xs.transpose();
    Xst.makeCompressed();
    std::vector<char> fix_s(q, 0);
    for (int a = 0; a < q; ++a) fix_s[a] = fixed[vars[a]];

    MatrixXd B_sub(q, m);
    if (have_start) {
      for (int a = 0; a < q; ++a) B_sub.row(a) = B.row(vars[a]);
    } else {
      B_sub.setZero();
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 2) num_threads(nt) if(nt > 1 && m > 1)
#endif
    for (int c = 0; c < m; ++c) {
      const VectorXd yc = Y.col(c);
      const VectorXd wc = W.col(W.cols() == 1 ? 0 : c);
      const VectorXd oc = O.col(O.cols() == 1 ? 0 : c);
      const VectorXd z = yc - oc;

      VectorXd beta(q);
      if (have_start) {
        beta = B_sub.col(c).cwiseMax(0.0);
      } else {
        // Scale-matched positive backprojection above offset (no ridge bias at iter 0)
        VectorXd resid = z.cwiseMax(0.0);
        beta = VectorXd::Zero(q);
        for (int a = 0; a < q; ++a) {
          double num = 0.0, den = 0.0;
          for (SparseMatrix<double>::InnerIterator it(Xs, a); it; ++it) {
            num += it.value() * resid[it.row()];
            den += it.value() * it.value();
          }
          if (den > 0.0) beta[a] = std::max(0.0, num / den);
        }
        VectorXd pred0 = Xs * beta;
        const double sum_p = pred0.sum(), sum_r = resid.sum();
        if (sum_p > 0.0 && sum_r > 0.0) beta *= (sum_r / sum_p);
        for (int a = 0; a < q; ++a) if (fix_s[a]) beta[a] = std::max(beta[a], 1e-4);
      }

      VectorXd eta_old = oc + Xs * beta;
      VectorXd mu = eta_old.cwiseMax(eps);
      VectorXd beta_old = beta;
      double prev_dev = pois_dev_col(yc, eta_old, wc);
      VectorXd pen(q), w_irls(n);

      // Per-channel cached symbolic Cholesky with NaturalOrdering (zero fill-in on banded PSF!)
      std::vector<int> prev_active;
      SparseMatrix<double> Xa_cache, Xat_cache;
      Eigen::SimplicialLLT<SparseMatrix<double>, Eigen::Lower, Eigen::NaturalOrdering<int>> llt_cache;
      bool llt_analyzed = false;

      for (int iter = 0; iter < maxit; ++iter) {
        for (int i = 0; i < n; ++i) {
          const double wi = wc[i] / std::max(mu[i], eps);
          w_irls[i] = std::isfinite(wi) && wi > 0.0 ? wi : 0.0;
        }
        std::vector<int> active;
        active.reserve(q);
        for (int a = 0; a < q; ++a) {
          if (fix_s[a]) {
            pen[a] = 0.0;
            active.push_back(a);
          } else if (beta[a] > 0.0) {
            pen[a] = lam_pass > 0.0 ? (0.25 * lam_pass) / (beta[a] * beta[a]) : 0.0;
            active.push_back(a);
          } else {
            pen[a] = INFINITY;
          }
        }
        if (active.empty()) break;

        const int na = (int)active.size();
        const bool same_act = (active == prev_active);
        if (!same_act) {
          Xa_cache = (na == q) ? Xs : subset_cols(Xs, active);
          Xat_cache = (na == q) ? Xst : SparseMatrix<double>(Xa_cache.transpose());
          Xat_cache.makeCompressed();
          prev_active = active;
          llt_analyzed = false;
        }

        VectorXd d_a(na), b0(na);
        for (int i = 0; i < na; ++i) { d_a[i] = pen[active[i]]; b0[i] = beta[active[i]]; }
        VectorXd rhs = Xat_cache * w_irls.cwiseProduct(z);
        VectorXd b_sub;
        if (!use_cg) {
          SparseMatrix<double> G = Xat_cache * w_irls.asDiagonal() * Xa_cache;
          for (int i = 0; i < na; ++i) G.coeffRef(i, i) += d_a[i];
          if (!llt_analyzed) {
            llt_cache.analyzePattern(G);
            llt_analyzed = true;
          }
          llt_cache.factorize(G);
          if (llt_cache.info() != Eigen::Success) {
            for (int i = 0; i < na; ++i) {
              double& dg = G.coeffRef(i, i);
              dg += std::max(1e-30, std::abs(dg) * 1e-12);
            }
            llt_cache.factorize(G);
          }
          if (llt_cache.info() == Eigen::Success) {
            b_sub = llt_cache.solve(rhs);
          } else {
            b_sub = cg_solve_normal(Xa_cache, w_irls, d_a, rhs, b0, 250, 1e-7);
          }
        } else {
          b_sub = cg_solve_normal(Xa_cache, w_irls, d_a, rhs, b0, 250, 1e-7);
        }
        if (!b_sub.allFinite()) break;
        b_sub = b_sub.cwiseMax(0.0);

        VectorXd b_prop = VectorXd::Zero(q);
        for (int i = 0; i < na; ++i) b_prop[active[i]] = b_sub[i];

        VectorXd eta_prop = oc + Xs * b_prop;
        bool supp_chg = false;
        for (int a = 0; a < q; ++a) {
          if (!fix_s[a] && ((b_prop[a] > 0.0) != (beta_old[a] > 0.0))) { supp_chg = true; break; }
        }

        const double dev_prop = pois_dev_col(yc, eta_prop, wc);
        const double val_prop = dev_prop + ridge_pen_val(b_prop, pen);
        const bool check_dec = (iter > 0 && !supp_chg);
        const double base_val = check_dec ? (prev_dev + ridge_pen_val(beta_old, pen)) : INFINITY;
        const double lim = std::isfinite(base_val) ? base_val + 1e-10 * std::max(1.0, std::abs(base_val)) : INFINITY;

        if (std::isfinite(val_prop) && val_prop <= lim) {
          beta = b_prop; eta_old = eta_prop; prev_dev = dev_prop;
        } else {
          double frac = 1.0; bool ok = false;
          for (int half = 0; half < 30; ++half) {
            frac *= 0.5;
            VectorXd bc = beta_old + frac * (b_prop - beta_old);
            VectorXd ec = eta_old + frac * (eta_prop - eta_old);
            double dc = pois_dev_col(yc, ec, wc);
            double vc = dc + ridge_pen_val(bc, pen);
            if (std::isfinite(vc) && vc <= lim) {
              beta = bc; eta_old = ec; prev_dev = dc; ok = true; break;
            }
          }
          if (!ok) break;
        }

        if (hard_thresh) {
          double mx = 0.0;
          for (int a = 0; a < q; ++a) if (!fix_s[a]) mx = std::max(mx, beta[a]);
          const double cut = std::max(1e-20, mx * thresh);
          bool any_rm = false;
          VectorXd b_trim = beta;
          for (int a = 0; a < q; ++a) {
            if (!fix_s[a] && beta[a] > 0.0 && beta[a] < cut) { b_trim[a] = 0.0; any_rm = true; }
          }
          if (any_rm) {
            VectorXd e_trim = oc + Xs * b_trim;
            double d_trim = pois_dev_col(yc, e_trim, wc);
            if (std::isfinite(d_trim)) { beta = b_trim; eta_old = e_trim; prev_dev = d_trim; }
          }
        }

        for (int i = 0; i < n; ++i) mu[i] = std::max(eta_old[i], eps);
        const double rel = (beta - beta_old).norm() / std::max(1e-12, beta.norm());
        beta_old = beta;
        if (iter > 0 && rel < tol) break;
      }
      B_sub.col(c) = beta;
    }

    B.setZero();
    for (int a = 0; a < q; ++a) B.row(vars[a]) = B_sub.row(a);
  };

  for (int pass = 0; pass < eff_group_maxit; ++pass) {
    if (pass > 0) {
      std::vector<int> next_vars;
      next_vars.reserve(vars.size());
      for (int j : vars) {
        const double mx = B.row(j).maxCoeff();
        if (fixed[j] || mx > 0.0) {
          next_vars.push_back(j);
          if (!fixed[j]) {
            const double avg = B.row(j).sum() / static_cast<double>(m);
            for (int c = 0; c < m; ++c) B(j, c) = avg;
          }
        }
      }
      vars.swap(next_vars);
      if (vars.empty()) break;
    }
    run_pass(lambda, true, pass > 0 || has_ext_start);
  }

  if (relaxed && !vars.empty()) {
    std::vector<int> next_vars;
    for (int j : vars) {
      if (fixed[j] || B.row(j).maxCoeff() > 0.0) {
        next_vars.push_back(j);
      }
    }
    vars.swap(next_vars);
    if (!vars.empty()) {
      run_pass(0.0, false, true);
      const VectorXd lower = VectorXd::Zero(p);
      Eigen::Map<Eigen::SparseMatrix<double>> X_map(X.rows(), X.cols(), X.nonZeros(),
        X.outerIndexPtr(), X.innerIndexPtr(), X.valuePtr());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 2) num_threads(nt) if(nt > 1 && m > 1)
#endif
      for (int c = 0; c < m; ++c) {
        VectorXd beta = B.col(c);
        VectorXd oc = O.col(O.cols() == 1 ? 0 : c);
        VectorXd eta = oc + X * beta;
        logcon::boundary_identity(X_map, Y.col(c), W.col(W.cols() == 1 ? 0 : c),
                                  beta, eta, lower, 1, true);
        B.col(c) = beta;
      }
    }
  }

  return Rcpp::List::create(Rcpp::Named("coefficients") = B);
}
