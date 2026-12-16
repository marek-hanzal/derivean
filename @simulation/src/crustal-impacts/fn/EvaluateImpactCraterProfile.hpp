#pragma once

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts {

// Evaluated single-crater profile at radial distance r from crater center.
struct CraterProfileEvaluation {
    double elevationDeltaMeters = 0.0;
    double radialSlopeMetersPerMeter = 0.0;
    double excavationDepthMeters = 0.0;
    double ejectaThicknessMeters = 0.0;
    double brecciaDamageBoost = 0.0;
    double wallTalusFraction = 0.0;
};

// Evaluates full physical crater contribution including tectonic degradation, volcanic mare burial fill, stratigraphic
// excavation depth, continuous ejecta thickness, shocked breccia optical boost, and inner-wall talus fraction.
[[nodiscard]] inline CraterProfileEvaluation evaluateImpactCraterProfile(const ImpactCraterRecord& crater,
                                                                         double radialDistanceMeters) noexcept {
    CraterProfileEvaluation evaluation{};
    const double rimRadius = static_cast<double>(crater.rimRadiusMeters);
    if (!(rimRadius > 0.0)) {
        return evaluation;
    }
    const double complexity = std::clamp(static_cast<double>(crater.complexityBlend), 0.0, 1.0);
    const double outerMultiple = computeEjectaOuterRadiusMultiple(complexity);
    const double normalizedRadius = radialDistanceMeters / rimRadius;
    if (normalizedRadius >= outerMultiple) {
        return evaluation;
    }

    const double degradation = std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0);
    const double retentionScale = std::max(1.0 - 0.85 * degradation, 0.0);
    const double effectiveExcavation = static_cast<double>(crater.excavationDepthMeters) * retentionScale;
    const double effectiveRim = static_cast<double>(crater.rimHeightMeters) * retentionScale;
    const double effectiveUplift = static_cast<double>(crater.centralUpliftHeightMeters) * retentionScale;
    const double burialFill = std::max(static_cast<double>(crater.burialFillMeters), 0.0);
    if (burialFill >= effectiveExcavation + effectiveRim) {
        return evaluation;
    }

    const double peakRingBlend = computePeakRingBlend(2.0 * rimRadius);
    double freshHeight = 0.0;
    double freshDerivativeByNormalized = 0.0;
    evaluateFreshCraterRawProfile(normalizedRadius, effectiveExcavation, effectiveRim, effectiveUplift, complexity,
                                  peakRingBlend, outerMultiple, freshHeight, freshDerivativeByNormalized);

    double finalHeight = freshHeight;
    double finalSlope = freshDerivativeByNormalized / rimRadius;

    // Lava embayment / mare flooding: fills bowl flat from bottom upward, then submerges rim if fill > excavation.
    if (burialFill > 0.0) {
        const double floodedFloorElevation = std::min(0.0, -effectiveExcavation + burialFill);
        const double excessSheetAboveDatum = std::max(0.0, burialFill - effectiveExcavation);
        const double filletScale = std::max(0.025 * (effectiveExcavation + effectiveRim), 0.25);

        const double deltaFloor = freshHeight - floodedFloorElevation;
        const double floorHypotenuse = std::sqrt(deltaFloor * deltaFloor + filletScale * filletScale);
        const double smoothStepWeight = 0.5 * (1.0 + deltaFloor / floorHypotenuse);
        const double filledHeight = 0.5 * (freshHeight + floodedFloorElevation + floorHypotenuse);
        const double filledSlope = finalSlope * smoothStepWeight;

        if (excessSheetAboveDatum > 0.0) {
            const double submerged = filledHeight - excessSheetAboveDatum;
            const double submergedHypotenuse = std::sqrt(submerged * submerged + filletScale * filletScale);
            const double smoothPositiveWeight = 0.5 * (1.0 + submerged / submergedHypotenuse);
            finalHeight = 0.5 * (submerged + submergedHypotenuse);
            finalSlope = filledSlope * smoothPositiveWeight;
        } else {
            finalHeight = filledHeight;
            finalSlope = filledSlope;
        }
    }

    const double freshness = 1.0 - 0.75 * degradation;
    const double burialExposure =
        std::clamp(1.0 - burialFill / std::max(effectiveExcavation + effectiveRim, 1.0), 0.0, 1.0);
    evaluation.elevationDeltaMeters = finalHeight;
    evaluation.radialSlopeMetersPerMeter = finalSlope;
    evaluation.excavationDepthMeters = std::max(0.0, -finalHeight);
    if (normalizedRadius >= 0.92 && finalHeight > 0.0) {
        evaluation.ejectaThicknessMeters = finalHeight;
    }

    const double outerFade =
        evaluateQuinticTaper(std::clamp((normalizedRadius - 1.0) / std::max(outerMultiple - 1.0, 1.0e-6), 0.0, 1.0));
    const double rimAndEjectaFocus =
        normalizedRadius >= 0.78 ? (evaluateCubicSmoothstep(0.78, 1.0, normalizedRadius) * outerFade) : 0.0;
    const double upliftFocus =
        effectiveUplift > 0.0 ? (0.55 * (1.0 - evaluateCubicSmoothstep(0.0, 0.45, normalizedRadius))) : 0.0;
    evaluation.brecciaDamageBoost =
        std::clamp(freshness * burialExposure * (0.88 * rimAndEjectaFocus + upliftFocus), 0.0, 0.95);

    if (normalizedRadius < 0.98 && burialExposure > 0.15) {
        const double innerBand = evaluateCubicSmoothstep(0.35, 0.65, normalizedRadius) *
                                 (1.0 - evaluateCubicSmoothstep(0.88, 0.98, normalizedRadius));
        evaluation.wallTalusFraction = std::clamp(innerBand * burialExposure * (0.55 + 0.35 * degradation), 0.0, 1.0);
    }
    return evaluation;
}

} // namespace derivean::simulation::crustalImpacts
