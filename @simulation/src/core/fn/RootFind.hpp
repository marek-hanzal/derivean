#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::core {

// Safeguarded Illinois modified regula falsi with bisection fallback for a strictly decreasing
// bracket residual(lo) > 0 > residual(hi) (Dowell & Jarratt 1971, credits/planet.md).
template <class Residual>
double illinoisRoot(double lo, double hi, double fLo, double fHi, Residual&& residual,
                    int maxIterations, double tol) {
    if (std::isnan(fLo) || std::isnan(fHi)) return std::midpoint(lo, hi);
    if (fLo <= 0.0) return lo;
    if (fHi >= 0.0) return hi;
    int stagnant = 0;
    int lastSide = 0;
    for (int i = 0; i < maxIterations && (hi - lo) > tol; ++i) {
        const double span = hi - lo;
        const double pad = std::min(0.25 * span, std::max(0.5 * tol, 1.0e-14 * span));
        const double denom = fLo - fHi;
        double mid;
        if (stagnant < 2 && denom > 0.0 && std::isfinite(denom)) {
            const double secant = lo + span * (fLo / denom);
            mid = std::isfinite(secant) ? std::clamp(secant, lo + pad, hi - pad)
                                        : std::midpoint(lo, hi);
        } else {
            mid = std::midpoint(lo, hi);
            stagnant = 0;
        }
        if (!(mid > lo && mid < hi)) {
            mid = std::midpoint(lo, hi);
            if (!(mid > lo && mid < hi)) break;
        }
        double fMid = residual(mid);
        if (std::isnan(fMid)) {
            const double half = std::midpoint(lo, hi);
            if (mid == half) break;
            mid = half;
            fMid = residual(mid);
            if (std::isnan(fMid)) break;
            stagnant = 0;
        }
        if (fMid == 0.0) return mid;
        if (fMid > 0.0) {
            lo = mid;
            fLo = fMid;
            if (lastSide == 1) fHi *= 0.5;
            lastSide = 1;
        } else {
            hi = mid;
            fHi = fMid;
            if (lastSide == -1) fLo *= 0.5;
            lastSide = -1;
        }
        if ((hi - lo) > 0.5 * span) ++stagnant;
        else stagnant = 0;
    }
    return std::midpoint(lo, hi);
}

} // namespace derivean::core
