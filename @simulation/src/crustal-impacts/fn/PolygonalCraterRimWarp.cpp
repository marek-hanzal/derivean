#include "crustal-impacts/fn/CraterAftermathInternal.hpp"

#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

// Disjoint-window evaluation of W(v) = innerSmoothstep(0.05, 0.65, v) * outerTaper((v - 1.15) / span) with zero
// divisions: [0.05, 0.65] and [1.15, warpOuterLimit] never overlap, and W(v) == 1 on [0.65, 1.15].
void evaluatePolygonalWarpWindow(double warpedRadius, double warpOuterLimit, double inverseWarpOuterSpan,
                                 double& windowOut, double& derivativeOut) noexcept {
    if (warpedRadius <= 0.05 || warpedRadius >= warpOuterLimit) {
        windowOut = 0.0;
        derivativeOut = 0.0;
        return;
    }
    if (warpedRadius < 0.65) {
        constexpr double inverseInnerSpan = 1.0 / 0.60;
        const double fraction = (warpedRadius - 0.05) * inverseInnerSpan;
        double taperDerivative = 0.0;
        const double taperValue = evaluateQuinticTaper(fraction, &taperDerivative);
        windowOut = 1.0 - taperValue;
        derivativeOut = -taperDerivative * inverseInnerSpan;
        return;
    }
    if (warpedRadius <= 1.15) {
        windowOut = 1.0;
        derivativeOut = 0.0;
        return;
    }
    const double outerFraction = (warpedRadius - 1.15) * inverseWarpOuterSpan;
    double outerTaperDerivative = 0.0;
    windowOut = evaluateQuinticTaper(outerFraction, &outerTaperDerivative);
    derivativeOut = outerTaperDerivative * inverseWarpOuterSpan;
}

// Inverts the exact area-linear forward radial map u^2 = v^2 * (1 + 2 * W(v) * P(theta)) for v >= 0 and returns
// its exact 2D polar Jacobian J(u, theta) = (v/u) * (dv/du) = 1 / (1 + (2 * W(v) + v * W'(v)) * P(theta)).
// Because u du = (1 + (2 W + v W') P(theta)) v dv is strictly linear in P(theta) (modes 3..7, orthogonal to oblique
// modes 0..2), evaluating unmultiplied base crater height h(v, theta) preserves exact flat complex floors AND exact
// 2D displaced bowl/rim volumes to machine precision without amplifying crater depth.
void invertAreaLinearPolygonalWarp(double ellipticalNormalizedRadius, double warpOuterLimit,
                                   double inverseWarpOuterSpan, double scaledPolygonal, double& warpedRadiusOut,
                                   double& radialPullbackJacobianOut) noexcept {
    if (!(ellipticalNormalizedRadius > 0.05) || ellipticalNormalizedRadius >= warpOuterLimit ||
        scaledPolygonal == 0.0) {
        warpedRadiusOut = ellipticalNormalizedRadius;
        radialPullbackJacobianOut = 1.0;
        return;
    }
    // Exact analytical closed form on the rim plateau [0.65, 1.15] where W(v) == 1 and W'(v) == 0 identically.
    if (ellipticalNormalizedRadius >= 0.65 && ellipticalNormalizedRadius <= 1.15) {
        const double plateauDenominator = std::max(1.0 + 2.0 * scaledPolygonal, 0.25);
        const double candidateRadius = ellipticalNormalizedRadius / std::sqrt(plateauDenominator);
        if (candidateRadius >= 0.65 && candidateRadius <= 1.15) {
            warpedRadiusOut = candidateRadius;
            radialPullbackJacobianOut = 1.0 / plateauDenominator;
            return;
        }
    }

    double initialWindow = 0.0;
    double initialDerivative = 0.0;
    evaluatePolygonalWarpWindow(ellipticalNormalizedRadius, warpOuterLimit, inverseWarpOuterSpan, initialWindow,
                                initialDerivative);
    double warpedRadius =
        ellipticalNormalizedRadius / std::sqrt(std::max(1.0 + 2.0 * initialWindow * scaledPolygonal, 0.25));
    const double radiusSquared = ellipticalNormalizedRadius * ellipticalNormalizedRadius;
    double lastAreaDenominator = 1.0;
    bool converged = false;
    for (int iteration = 0; iteration < 4; ++iteration) {
        double window = 0.0;
        double windowDerivative = 0.0;
        evaluatePolygonalWarpWindow(warpedRadius, warpOuterLimit, inverseWarpOuterSpan, window, windowDerivative);
        const double residual = warpedRadius * warpedRadius * (1.0 + 2.0 * window * scaledPolygonal) - radiusSquared;
        lastAreaDenominator = std::max(1.0 + (2.0 * window + warpedRadius * windowDerivative) * scaledPolygonal, 0.25);
        const double derivative = 2.0 * std::max(warpedRadius, 1.0e-12) * lastAreaDenominator;
        const double step = residual / derivative;
        warpedRadius = std::max(0.0, warpedRadius - step);
        if (std::abs(step) <= 1.0e-15 * std::max(warpedRadius, 1.0)) {
            converged = true;
            break;
        }
    }
    if (!converged) {
        double finalWindow = 0.0;
        double finalWindowDerivative = 0.0;
        evaluatePolygonalWarpWindow(warpedRadius, warpOuterLimit, inverseWarpOuterSpan, finalWindow,
                                    finalWindowDerivative);
        lastAreaDenominator =
            std::max(1.0 + (2.0 * finalWindow + warpedRadius * finalWindowDerivative) * scaledPolygonal, 0.25);
    }
    warpedRadiusOut = warpedRadius;
    radialPullbackJacobianOut = 1.0 / lastAreaDenominator;
}

} // namespace

bool applyPolygonalCraterRimWarp(const PreparedObliqueCraterGeometry& geometry, const AzimuthalHarmonicBasis& harmonics,
                                 const CraterAftermathState& state, double ellipticalNormalizedRadius,
                                 double warpOuterLimit, double inverseWarpOuterSpan, double& warpedRadiusOut,
                                 double& radialPullbackJacobianOut) noexcept {
    warpedRadiusOut = ellipticalNormalizedRadius;
    radialPullbackJacobianOut = 1.0;
    if (!(ellipticalNormalizedRadius > 0.05) || !(ellipticalNormalizedRadius < warpOuterLimit)) {
        return true;
    }
    const auto mode = [&](std::size_t order, std::uint64_t bits) noexcept {
        return evaluatePhaseShiftedHarmonic(harmonics.cosines[order], harmonics.sines[order], bits);
    };
    const std::uint64_t craterSeed = state.craterAftermathSeed;
    const double polygonalSum = 0.036 * mode(3U, craterSeed) + 0.042 * mode(4U, craterSeed >> 5U) +
                                0.030 * mode(5U, craterSeed >> 10U) + 0.020 * mode(6U, craterSeed >> 15U) +
                                0.014 * mode(7U, craterSeed >> 20U);
    const double warpScale = 0.70 + 0.30 * state.freshnessFraction;
    invertAreaLinearPolygonalWarp(ellipticalNormalizedRadius, warpOuterLimit, inverseWarpOuterSpan,
                                  warpScale * polygonalSum, warpedRadiusOut, radialPullbackJacobianOut);
    return warpedRadiusOut < geometry.outerMultiple;
}

} // namespace derivean::simulation::crustalImpacts::detail
