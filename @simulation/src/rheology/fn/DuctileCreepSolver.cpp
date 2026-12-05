// Safeguarded Halley-Newton solver for the shared-stress parallel composite creep equation
// (Ranalli 1995 §4.2; Hirth & Kohlstedt 2003; Gleason & Tullis 1995; Spiegelman et al. 2016).
#include "rheology/fn/LidStrengthInternal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::rheology {

// Solves the exact strictly-increasing, strictly-convex shared-stress composite creep equation
//   f(sigma) = eps_diff(sigma) + eps_disl(sigma) + eps_quartz(sigma) - rate = 0
// on (0, 8*sigmaLimit) via safeguarded Halley-Newton (1-3 iterations to < 1e-12 residual)
// with loop-invariant reciprocals and analytical single-mechanism shortcuts.
double solveCappedDuctileViscosity(double rate, double inverseRate, double cap, double yield,
                                   double etaDiff, double etaDislRef, double etaQuartzRef,
                                   double dislStrainFactor, double quartzRoot4) {
    const double sigmaCap = 2.0 * cap * rate;
    if (!(yield > 0.0) || !(sigmaCap > 0.0)) return 0.0;
    // Include the Perzyna background stress 2*eta_bg*rate consistently in sigmaLimit and match
    // smoothMinP8's exact r <= 0.125 cutoff (8*sigmaLimit) for zero branch-boundary discontinuity.
    const double sigmaYield = yield + 2.0 * PerzynaBackgroundEta * rate;
    const double sigmaLimit = std::min(sigmaYield, sigmaCap);
    const double sigmaFastHi = 8.0 * sigmaLimit;
    const bool allPositive = (etaDiff > 0.0) && (etaDislRef > 0.0) && (etaQuartzRef > 0.0);
    const bool hasDisl = allPositive && (etaDislRef < ActiveMechanismCeiling);
    const bool hasQuartz = allPositive && (etaQuartzRef < ActiveMechanismCeiling);
    const double inv2EtaDiff = allPositive ? (0.5 / etaDiff) : 0.0;
    const double invDislScale = hasDisl ? (0.5 / (etaDislRef * ReferenceStrain)) : 0.0;
    const double invQuartzScale = hasQuartz ? (0.5 / (etaQuartzRef * ReferenceStrain)) : 0.0;

    const auto evalFast = [&](double s) -> DuctileCreepRates {
        if (!allPositive) return evalDuctileCreepRates(s, etaDiff, etaDislRef, etaQuartzRef);
        DuctileCreepRates r{};
        r.diff = s * inv2EtaDiff;
        if (hasDisl) {
            const double u = s * invDislScale;
            r.disl = u < 1.0e40 ? ReferenceStrain * (u * u * u * std::sqrt(u))
                                : std::numeric_limits<double>::infinity();
        }
        if (hasQuartz) {
            const double v = s * invQuartzScale;
            const double v2 = v * v;
            r.quartz = v < 1.0e40 ? ReferenceStrain * (v2 * v2)
                                  : std::numeric_limits<double>::infinity();
        }
        return r;
    };

    // Smooth-knee fast-path: when ductile creep at 8*sigmaLimit produces strain rate <= rate,
    // sigma_ductile >= 8*sigmaLimit (smoothMinP8 exact cutoff r <= 0.125), purely cap/yield-governed.
    if (evalFast(sigmaFastHi).total() <= rate) {
        return std::min(cap, smoothMinP8(yield * inverseRate + PerzynaBackgroundEta, cap));
    }

    double hi = sigmaFastHi;
    if (etaDiff > 0.0) hi = std::min(hi, 2.0 * etaDiff * rate);
    if (allPositive && !hasDisl && !hasQuartz) {
        return std::min(cap, smoothMinP8(smoothMinP8(hi * inverseRate, cap), yield * inverseRate + PerzynaBackgroundEta));
    }
    if (hasQuartz) {
        const double sigmaQ = 2.0 * etaQuartzRef * ReferenceStrain * quartzRoot4;
        if (!hasDisl && sigmaQ <= hi && sigmaQ * inv2EtaDiff <= 1.0e-12 * rate) {
            return std::min(cap, smoothMinP8(smoothMinP8(sigmaQ * inverseRate, cap), yield * inverseRate + PerzynaBackgroundEta));
        }
        hi = std::min(hi, sigmaQ * (1.0 + 1.0e-12));
    }
    double sigma = hi;
    if (hasDisl) {
        const double sigmaDisl = 2.0 * etaDislRef * dislStrainFactor * rate;
        if (sigmaDisl < sigma) sigma = sigmaDisl;
    }

    auto runHalley = [&](double& s, double& loBound, double& hiBound, const auto& evalStep) {
        constexpr int MaxIters = 16;
        for (int it = 0; it < MaxIters; ++it) {
            double total = 0.0, denom = 0.0, second = 0.0;
            evalStep(s, total, denom, second);
            const double res = total - rate;
            if (std::abs(res) <= 1.0e-12 * rate) break;
            if (res > 0.0) { if (s < hiBound) hiBound = s; } else { if (s > loBound) loBound = s; }
            double next = 0.5 * (loBound + hiBound);
            if (denom > 0.0 && std::isfinite(res) && std::isfinite(denom)) {
                const double d2 = denom * denom;
                const double hDen = d2 - 0.5 * res * second;
                next = s - s * (hDen > 0.25 * d2 ? (res * denom) / hDen : (res / denom));
            }
            if (!(next > loBound && next < hiBound)) next = 0.5 * (loBound + hiBound);
            if (std::abs(next - s) <= 1.0e-13 * s) { s = next; break; }
            s = next;
        }
    };

    double lo = 0.0;
    if (hasDisl && !hasQuartz) {
        // Specialized mantle-olivine (diff + disl) safeguarded Halley loop: zero quartz branches, 1 fdiv/iter.
        runHalley(sigma, lo, hi, [&](double s, double& total, double& denom, double& second) {
            const double rDiff = s * inv2EtaDiff;
            const double u = s * invDislScale;
            const double rDisl = u < 1.0e40 ? ReferenceStrain * (u * u * u * std::sqrt(u))
                                            : std::numeric_limits<double>::infinity();
            total = rDiff + rDisl;
            denom = rDiff + StressExponent * rDisl;
            second = 8.75 * rDisl;
        });
    } else {
        runHalley(sigma, lo, hi, [&](double s, double& total, double& denom, double& second) {
            const DuctileCreepRates r = evalFast(s);
            total = r.total();
            denom = r.stressWeightedDeriv();
            second = 8.75 * r.disl + 12.0 * r.quartz;
        });
    }
    return std::min(cap, smoothMinP8(smoothMinP8(sigma * inverseRate, cap), yield * inverseRate + PerzynaBackgroundEta));
}

} // namespace derivean::rheology
