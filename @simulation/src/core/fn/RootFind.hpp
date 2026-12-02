#pragma once

#include <cmath>
#include <numeric>

namespace derivean::sim {

// Safeguarded Illinois modified regula falsi with bisection fallback for a strictly decreasing
// bracket residual(lo) > 0 > residual(hi) (Dowell & Jarratt 1971, credits/planet.md).
template <class Residual>
double illinoisRoot(double lo, double hi, double fLo, double fHi, Residual&& residual,
                    int maxIterations, double tol) {
    if (fLo <= 0.0) return lo;
    if (fHi >= 0.0) return hi;
    int stagnant = 0;
    int lastSide = 0;
    for (int i = 0; i < maxIterations && (hi - lo) > tol; ++i) {
        double mid;
        const double denom = fLo - fHi;
        if (stagnant < 2 && denom > 0.0) {
            const double secant = lo + (hi - lo) * (fLo / denom);
            const double margin = 1.0e-3 * (hi - lo);
            mid = (secant > lo + margin && secant < hi - margin) ? secant : std::midpoint(lo, hi);
        } else {
            mid = std::midpoint(lo, hi);
            stagnant = 0;
        }
        const double fMid = residual(mid);
        if (fMid == 0.0) return mid;
        const double prevSpan = hi - lo;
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
        if ((hi - lo) > 0.5 * prevSpan) ++stagnant;
        else stagnant = 0;
    }
    return std::midpoint(lo, hi);
}

} // namespace derivean::sim
