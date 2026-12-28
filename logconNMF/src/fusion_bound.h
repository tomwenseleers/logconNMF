#pragma once
#include <array>
#include <cmath>
#include <limits>

// Whenever a.z <= 0 for the two nonnegative signal totals z = m - o,
// Poisson deviance / 2 is at least y.log(1 + t*a) - t*a.o for t >= 0
// and 1 + t*a > 0. Any t gives a valid bound. Bisection improves it.
namespace fusion_screen {
using A = std::array<long double, 4>;
inline long double lower(const A &y, const A &o, int j, long double a, long double b) {
    long double base = a * o[j] + b * o[j + 2];
    long double slope = a * y[j] + b * y[j + 2] - base;
    if (!(slope > 0))
        return 0;
    long double hi = .999L / std::max(-a, -b), lo = 0;
    for (int k = 0; k < 12; ++k) {
        long double t = .5L * (lo + hi);
        long double grad = a * y[j] / (1 + t * a) + b * y[j + 2] / (1 + t * b) - base;
        if (grad > 0)
            lo = t;
        else
            hi = t;
    }
    long double z = y[j] * std::log1p(lo * a) + y[j + 2] * std::log1p(lo * b) - lo * base;
    return std::max(0.L, z);
}
// A rank-one signal has one common row share in [0,1] across ion groups.
// Each interval supplies two half-space inequalities. Test the two groups
// separately and sum the lower bounds, then bisect any unresolved interval.
inline bool reject(const A &y, const A &o, long double cap, long double lo = 0, long double hi = 1,
                   int depth = 5) {
    long double cost = 0;
    for (int j = 0; j < 2; ++j) {
        long double d = 0;
        if (hi < 1)
            d = lower(y, o, j, 1 - hi, -hi);
        if (lo > 0)
            d = std::max(d, lower(y, o, j, lo - 1, lo));
        cost += 2 * d;
    }
    if (cost > cap)
        return true;
    if (!depth)
        return false;
    long double mid = .5L * (lo + hi);
    return reject(y, o, cap, lo, mid, depth - 1) && reject(y, o, cap, mid, hi, depth - 1);
}
inline bool impossible(const A &y, const A &o, long double budget, long double longest, int blocks,
                       int ions) {
    if (!std::isfinite(budget) || budget < 0)
        return false;
    long double size = 1 + budget;
    for (int j = 0; j < 4; ++j) {
        if (!std::isfinite(y[j] + o[j]) || y[j] < 0 || o[j] < 0)
            return false;
        size += y[j] + o[j];
    }
    // A wide guard on the lower bound. Tested multipliers are below 32.
    long double guard = std::max(1e-8L, 1024.L * std::numeric_limits<double>::epsilon() *
                                            (longest + (long double)blocks * ions + 8));
    if (guard > .01L)
        return false;
    return reject(y, o, budget + guard * size + 1e-5L);
}
} // namespace fusion_screen
