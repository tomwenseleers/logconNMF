#pragma once
#include <algorithm>
#include <array>
#include <limits>
#include <cmath>

inline bool rank_one_excluded(const std::array<long double, 4> &counts,
                              const std::array<long double, 4> &offset, long double budget,
                              long double longest_sum, int blocks, int ions) {
    if (!std::isfinite(budget))
        return false;
    // Widen the necessary intervals to cover floating-point summation error.
    const long double margin = std::max(1e-9L, 16.0L * std::numeric_limits<double>::epsilon() *
                                                   (longest_sum + (long double)blocks * ions + 8));
    if (margin >= 0.25L)
        return false;
    budget = (1 + margin) * budget + 1e-7L;
    std::array<long double, 4> lower, upper;
    for (int i = 0; i < 4; ++i) {
        long double y = counts[i], o = offset[i], half = budget / 2;
        long double slack = margin * (1 + y + o);
        lower[i] = std::max(0.0L, y - std::sqrt(budget * y) - o - slack);
        upper[i] = y + half + std::sqrt(budget * y + half * half) - o + slack;
        if (upper[i] < 0)
            return true;
    }
    return lower[0] * lower[3] > upper[1] * upper[2] || lower[1] * lower[2] > upper[0] * upper[3];
}
