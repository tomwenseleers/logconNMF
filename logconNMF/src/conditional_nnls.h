#pragma once
#include <RcppEigen.h>
#include <vector>

// Shared solvers for individual windows and the batch dictionary.
namespace logcon_nnls {
using Eigen::MatrixXd;
using Eigen::VectorXd;
// Lawson-Hanson active set. Solve the restricted problems on the design itself,
// so a pair of nearly collinear spectral directions does not square the condition number.
inline VectorXd cone_solve(const MatrixXd &a, const VectorXd &b) {
    const int n = a.cols();
    VectorXd x = VectorXd::Zero(n);
    if (n == 0 || a.rows() == 0)
        return x;
    std::vector<bool> active(n, false);
    const double tol = 10 * std::numeric_limits<double>::epsilon() * std::max(a.rows(), a.cols()) *
                       std::max(1e-80, a.cwiseAbs().colwise().sum().maxCoeff()) *
                       std::max(1e-80, b.norm());
    for (int pass = 0; pass < 3 * n + 10; ++pass) {
        VectorXd grad = a.transpose() * (b - a * x);
        int add = -1;
        double best = tol;
        for (int j = 0; j < n; ++j)
            if (!active[j] && grad[j] > best) {
                best = grad[j];
                add = j;
            }
        if (add < 0)
            return x;
        active[add] = true;
        for (int it = 0; it < n + 1; ++it) {
            std::vector<int> ids;
            for (int j = 0; j < n; ++j)
                if (active[j])
                    ids.push_back(j);
            if (ids.empty())
                break;
            MatrixXd sub(a.rows(), ids.size());
            for (int k = 0; k < (int)ids.size(); ++k)
                sub.col(k) = a.col(ids[k]);
            VectorXd sol = sub.colPivHouseholderQr().solve(b);
            double step = 1;
            int drop = -1;
            for (int k = 0; k < (int)ids.size(); ++k)
                if (sol[k] <= 0) {
                    int j = ids[k];
                    double s = x[j] > 0 ? x[j] / (x[j] - sol[k]) : 0;
                    if (s <= step) {
                        step = s;
                        drop = j;
                    }
                }
            for (int k = 0; k < (int)ids.size(); ++k)
                x[ids[k]] += step * (sol[k] - x[ids[k]]);
            if (drop < 0)
                break;
            x[drop] = 0;
            active[drop] = false;
        }
    }
    return x.cwiseMax(0.);
}

inline void weighted_scan(const Eigen::Map<Eigen::MatrixXd> &y,
                          const Eigen::Map<Eigen::MatrixXd> &offset, int r, const MatrixXd &a,
                          VectorXd &x, double phi, bool exact = false) {
    const int K = a.cols();
    VectorXd yy = y.row(r), bg = offset.row(r), target = yy - bg;
    for (int it = 0; it < (exact ? 3 : 2); ++it) {
        VectorXd pred = bg + a * x;
        VectorXd w = ((!exact && it == 0) ? yy : pred)
                         .cwiseMax(exact ? 1. : std::max(1., phi))
                         .cwiseInverse();
        if (exact) {
            VectorXd root = w.cwiseSqrt();
            x = cone_solve(root.asDiagonal() * a, root.cwiseProduct(target));
            continue;
        }
        MatrixXd aw = a.transpose() * w.asDiagonal(), G = aw * a;
        VectorXd score = aw * target - G * x;
        for (int sweep = 0; sweep < 32; ++sweep) {
            double largest = 0;
            for (int k = 0; k < K; ++k) {
                double change = std::max(0., x[k] + score[k] / std::max(G(k, k), 1e-60)) - x[k];
                x[k] += change;
                score.noalias() -= G.col(k) * change;
                largest = std::max(largest, std::abs(change));
            }
            if (largest < 1e-6 * std::max(1., x.maxCoeff()))
                break;
        }
    }
}
} // namespace logcon_nnls
