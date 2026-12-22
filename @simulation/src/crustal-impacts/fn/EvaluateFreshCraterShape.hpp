#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"

#include <algorithm>

namespace derivean::simulation::crustalImpacts {

[[nodiscard]] inline double evaluateCubicSmoothstep(double edgeLow, double edgeHigh, double value) noexcept {
    if (!(edgeHigh > edgeLow)) {
        return value >= edgeHigh ? 1.0 : 0.0;
    }
    const double fraction = std::clamp((value - edgeLow) / (edgeHigh - edgeLow), 0.0, 1.0);
    return fraction * fraction * (3.0 - 2.0 * fraction);
}

// Quintic C^2 taper: 1 at s = 0, 0 at s = 1, zero first and second derivatives at both endpoints.
// Factored as (1 - s)^3 * (1 + 3 s + 6 s^2) to eliminate catastrophic cancellation near s = 1.
[[nodiscard]] inline double evaluateQuinticTaper(double fraction, double* derivativeOut = nullptr) noexcept {
    const double clamped = std::clamp(fraction, 0.0, 1.0);
    const double remaining = 1.0 - clamped;
    const double squared = clamped * clamped;
    if (derivativeOut != nullptr) {
        *derivativeOut = (fraction > 0.0 && fraction < 1.0) ? (-30.0 * squared * remaining * remaining) : 0.0;
    }
    return remaining * remaining * remaining * (1.0 + clamped * (3.0 + 6.0 * clamped));
}

// Quintic C^2 smoothstep: 0 at edgeLow, 1 at edgeHigh, zero first and second derivatives at both endpoints.
[[nodiscard]] inline double evaluateQuinticSmoothstep(double edgeLow, double edgeHigh, double value,
                                                      double* derivativeOut = nullptr) noexcept {
    if (!(edgeHigh > edgeLow)) {
        if (derivativeOut != nullptr) {
            *derivativeOut = 0.0;
        }
        return value >= edgeHigh ? 1.0 : 0.0;
    }
    const double span = edgeHigh - edgeLow;
    const double fraction = (value - edgeLow) / span;
    double taperDerivative = 0.0;
    const double taperValue = evaluateQuinticTaper(fraction, derivativeOut != nullptr ? &taperDerivative : nullptr);
    if (derivativeOut != nullptr) {
        *derivativeOut = -taperDerivative / span;
    }
    return 1.0 - taperValue;
}

// Gravity-scaled peak-ring transition D_pr(g) = D_pr,Earth * (9.81 / g) (Melosh 1989; Baker et al. 2011).
[[nodiscard]] inline double computePeakRingBlend(
    double craterDiameterMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double gravityScale = earthReferenceSurfaceGravityMetersPerSecondSquared / safeGravity;
    return evaluateCubicSmoothstep(peakRingTransitionStartDiameterMeters * gravityScale,
                                   peakRingTransitionEndDiameterMeters * gravityScale, craterDiameterMeters);
}

[[nodiscard]] inline double computeEjectaOuterRadiusMultiple(double complexityBlend) noexcept {
    const double clamped = std::clamp(complexityBlend, 0.0, 1.0);
    return simpleEjectaOuterRadiusMultiple +
           clamped * (complexEjectaOuterRadiusMultiple - simpleEjectaOuterRadiusMultiple);
}

// Strictly monotonic interior wall shape Phi_wall(u) in [0, 1] with concentric gravity-slump terraces for complex
// craters (Melosh 1989; Pike 1977). Guarantees Phi_wall(0)=0, Phi_wall'(0)=0, Phi_wall(1)=1, Phi_wall'(u) >= 0.
void evaluateCraterInteriorWallShape(double normalizedRadius, double complexityBlend, double peakRingBlend,
                                     double& wallHeightOut, double& wallDerivativeOut) noexcept;

// Even C^2 central uplift peak transitioning smoothly to an axisymmetric peak ring for D > 60-120 km (Melosh 1989).
void evaluateCentralUpliftShape(double normalizedRadius, double peakRingBlend, double& upliftHeightOut,
                                double* upliftDerivativeOut = nullptr) noexcept;

void evaluateCentralUpliftShape(double normalizedRadius, double peakRingBlend, double& upliftHeightOut,
                                double& upliftDerivativeOut) noexcept;

// Continuous ejecta blanket shape E(u) = u^-3 * w_taper((u - 1) / (u_outer - 1)) on [1, u_outer] (Melosh 1989).
void evaluateExteriorEjectaShape(double normalizedRadius, double outerRadiusMultiple, double& ejectaHeightOut,
                                 double& ejectaDerivativeOut) noexcept;

// Evaluates fresh C^1 crater height and dimensionless derivative dHeight/d(r/R) across [0, u_outer] with smooth
// cubic Hermite crest rounding on [1 - epsilon, 1 + epsilon]. Strictly affine in (excavation, rim, uplift).
void evaluateFreshCraterRawProfile(double normalizedRadius, double excavationDepthMeters, double rimHeightMeters,
                                   double centralUpliftHeightMeters, double complexityBlend, double peakRingBlend,
                                   double outerRadiusMultiple, double& heightMetersOut,
                                   double& derivativeByNormalizedRadiusOut) noexcept;

// Derivative-free height-only evaluation of evaluateFreshCraterRawProfile for tangent-slope-free callers (exact parity
// on interior, exterior, and rim-crest Hermite bridge while skipping unused derivative terms and divisions).
[[nodiscard]] double evaluateFreshCraterRawHeightOnly(double normalizedRadius, double excavationDepthMeters,
                                                      double rimHeightMeters, double centralUpliftHeightMeters,
                                                      double complexityBlend, double peakRingBlend,
                                                      double outerRadiusMultiple, double inverseEjectaSpan) noexcept;

} // namespace derivean::simulation::crustalImpacts
