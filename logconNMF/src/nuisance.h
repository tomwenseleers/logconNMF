#ifndef LOGCON_NUISANCE_H
#define LOGCON_NUISANCE_H
#include <vector>
#include <limits>
#include <cmath>
namespace logcon {
inline Eigen::VectorXd nuisance_qp(const Eigen::MatrixXd& G, const Eigen::VectorXd& h,
                                   const std::vector<char>& bounded, bool cholesky = false,
                                   const Eigen::VectorXd* initial = nullptr) {
  using Eigen::MatrixXd; using Eigen::VectorXd;
  const int q = h.size();
  if (!q) return VectorXd();
  if (q == 1) return VectorXd::Constant(1, G(0, 0) > 0 ? (bounded[0] ? std::max(0.0, h[0] / G(0, 0)) : h[0] / G(0, 0)) : 0);
  VectorXd d = G.diagonal().cwiseMax(1e-300).cwiseSqrt();
  VectorXd inv_d = d.cwiseInverse();
  MatrixXd A = inv_d.asDiagonal() * G * inv_d.asDiagonal();
  VectorXd b = h.cwiseProduct(inv_d), x = VectorXd::Zero(q);
  const bool have_start = initial && initial->size() == q && initial->allFinite();
  bool start_pending = have_start;
  if (have_start) {
    x = d.cwiseProduct(*initial);
    for (int j = 0; j < q; ++j) if (bounded[j]) x[j] = std::max(0., x[j]);
  }
  std::vector<char> passive(q, 0);
  for (int j = 0; j < q; ++j) passive[j] = !bounded[j] || (have_start && x[j] > 0);
  std::vector<int> free; free.reserve(q);
  auto solve = [&]() {
    free.clear();
    for (int j = 0; j < q; ++j) if (passive[j]) free.push_back(j);
    const int nf = (int)free.size();
    VectorXd z = VectorXd::Zero(q);
    if (nf) {
      MatrixXd H(nf, nf); VectorXd c(nf);
      for (int a = 0; a < nf; ++a) {
        c[a] = b[free[a]];
        for (int k = 0; k < nf; ++k) H(a, k) = A(free[a], free[k]);
      }
      VectorXd v; bool solved = false;
      if (cholesky) {
        Eigen::LLT<MatrixXd> factor(H);
        if (factor.info() == Eigen::Success && factor.rcond() > 1e-12) {
          v = factor.solve(c);
          const double scale = H.cwiseAbs().rowwise().sum().maxCoeff() * v.lpNorm<Eigen::Infinity>() +
            c.lpNorm<Eigen::Infinity>();
          double res_norm = v.allFinite() ? (H * v - c).lpNorm<Eigen::Infinity>() : R_PosInf;
          // Skip scalar long-double iterative refinement when LLT is already accurate.
          if (res_norm > 1e-13 * std::max(1e-300, scale) && v.allFinite()) {
            for (int refinement = 0; refinement < 2; ++refinement) {
              VectorXd residual(nf);
              for (int i = 0; i < nf; ++i) {
                long double value = c[i];
                for (int j = 0; j < nf; ++j) value -= (long double)H(i, j) * v[j];
                residual[i] = (double)value;
              }
              VectorXd correction = factor.solve(residual); v += correction;
              if (correction.lpNorm<Eigen::Infinity>() <= std::numeric_limits<double>::epsilon() * v.lpNorm<Eigen::Infinity>()) break;
            }
            res_norm = v.allFinite() ? (H * v - c).lpNorm<Eigen::Infinity>() : R_PosInf;
          }
          solved = v.allFinite() && res_norm <= 1e-11 * std::max(1e-300, scale);
        }
      }
      if (!solved) v = H.colPivHouseholderQr().solve(c);
      for (int a = 0; a < nf; ++a) z[free[a]] = v[a];
    }
    return z;
  };
  if (!have_start) x = solve();
  const double tol = 1e-12 * std::max(std::numeric_limits<double>::min(), b.lpNorm<Eigen::Infinity>());
  for (int outer = 0; outer < 10 * q * q; ++outer) {
    VectorXd gradient = b - A * x;
    int enter = -1; double best = tol;
    for (int j = 0; j < q; ++j) if (!passive[j] && gradient[j] > best) { best = gradient[j]; enter = j; }
    if (enter < 0 && !start_pending) break;
    if (enter >= 0) passive[enter] = 1;
    start_pending = false;
    for (int inner = 0; inner < 10 * q; ++inner) {
      VectorXd z = solve(); bool positive = true;
      for (int j = 0; j < q; ++j) if (passive[j] && bounded[j] && z[j] <= 0) { positive = false; break; }
      if (positive) { x = z; break; }
      double fraction = 1;
      for (int j = 0; j < q; ++j) if (passive[j] && bounded[j] && z[j] <= 0)
        fraction = std::min(fraction, x[j] / std::max(1e-300, x[j] - z[j]));
      x += fraction * (z - x);
      const double x_lim = 1e-14 * std::max(std::numeric_limits<double>::min(), x.lpNorm<Eigen::Infinity>());
      for (int j = 0; j < q; ++j) if (passive[j] && bounded[j] && x[j] <= x_lim) { x[j] = 0; passive[j] = 0; }
    }
  }
  return x.cwiseProduct(inv_d);
}
}
#endif
