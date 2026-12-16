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

// Compact-support C^2 polynomial smooth-max(valueA, valueB) with half-width filletHalfWidth >= 0.
// Guarantees exact equality to max(valueA, valueB) whenever |valueA - valueB| >= filletHalfWidth,
// continuous C^2 shoreline transitions, and zero artificial elevation offset outside the transition band.
inline void evaluateCompactSmoothMaximum(double valueA, double derivativeA, double valueB, double filletHalfWidth,
                                         double& maximumOut, double& derivativeOut) noexcept {
    const double difference = valueA - valueB;
    if (!(filletHalfWidth > 0.0) || difference >= filletHalfWidth) {
        if (valueA >= valueB) {
            maximumOut = valueA;
            derivativeOut = derivativeA;
        } else {
            maximumOut = valueB;
            derivativeOut = 0.0;
        }
        return;
    }
    if (difference <= -filletHalfWidth) {
        maximumOut = valueB;
        derivativeOut = 0.0;
        return;
    }
    const double fraction = (difference + filletHalfWidth) / (2.0 * filletHalfWidth);
    const double squared = fraction * fraction;
    const double cubed = squared * fraction;
    maximumOut = valueB + (2.0 * filletHalfWidth) * cubed * (1.0 - 0.5 * fraction);
    const double weight = squared * (3.0 - 2.0 * fraction);
    derivativeOut = derivativeA * weight;
}

// Evaluates full physical crater contribution including tectonic degradation, C^1 continuous mare/flood burial fill,
// stratigraphic excavation depth, continuous ejecta thickness, shocked breccia optical boost, and inner-wall talus.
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

    // C^1 continuous flood/mare embayment:
    // Stage 1 fills only the interior bowl (r < R_rim) from the floor upward with fillet vanishing linearly as
    // burialFill -> 0 and strictly bounded below the rim crest so r >= R_rim is C^2 untouched (zero outer-edge jump).
    // Stage 2 submerges the rim & ejecta smoothly below excessSheetAboveDatum with compact-support smooth-max whose
    // half-width is strictly < excessSheetAboveDatum so height and slope vanish identically near r == outerMultiple.
    if (burialFill > 0.0) {
        const double totalRelief = effectiveExcavation + effectiveRim;
        const double baseFilletScale = 0.025 * totalRelief;
        const double floodedFloorElevation = std::min(0.0, -effectiveExcavation + burialFill);
        const double excessSheetAboveDatum = std::max(0.0, burialFill - effectiveExcavation);

        double filledHeight = finalHeight;
        double filledSlope = finalSlope;
        if (normalizedRadius < 1.0) {
            const double floorFillet =
                std::min({baseFilletScale, 0.35 * burialFill, std::max(0.35 * effectiveRim, 0.0)});
            evaluateCompactSmoothMaximum(finalHeight, finalSlope, floodedFloorElevation, floorFillet, filledHeight,
                                         filledSlope);
        }

        if (excessSheetAboveDatum > 0.0) {
            const double remainingProtrusion = std::max(0.0, effectiveRim - excessSheetAboveDatum);
            const double submergenceFillet =
                std::min({baseFilletScale, 0.35 * excessSheetAboveDatum, 0.45 * remainingProtrusion});
            evaluateCompactSmoothMaximum(filledHeight - excessSheetAboveDatum, filledSlope, 0.0, submergenceFillet,
                                         finalHeight, finalSlope);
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
