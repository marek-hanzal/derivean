#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts {

// Evaluated single-crater profile at local tangent-plane displacement (downrangeMeters, crossrangeMeters).
struct CraterProfileEvaluation {
    double elevationDeltaMeters = 0.0;
    double radialSlopeMetersPerMeter = 0.0;
    double downrangeSlopeMetersPerMeter = 0.0;
    double crossrangeSlopeMetersPerMeter = 0.0;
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

// Evaluates full physical 2D oblique/grazing crater profile using precomputed elliptical axes and harmonic
// coefficients: strictly conserves area (pi * a * b == pi * R_rim^2) and 2D displaced volume while producing
// Messier-style elongated bowls (< 15 deg), downrange tongues (15-45 deg), and bilateral butterfly wings (< 15 deg).
[[nodiscard]] inline CraterProfileEvaluation evaluateObliqueImpactCraterProfileWithGeometry(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    CraterProfileEvaluation evaluation{};
    if (!(geometry.rimRadiusMeters > 0.0) || !(geometry.semiMajorAxisMeters > 0.0) ||
        !(geometry.semiMinorAxisMeters > 0.0)) {
        return evaluation;
    }

    const double normalizedAlong = downrangeMeters / geometry.semiMajorAxisMeters;
    const double normalizedCross = crossrangeMeters / geometry.semiMinorAxisMeters;
    const double ellipticalNormalizedRadius = std::hypot(normalizedAlong, normalizedCross);
    if (ellipticalNormalizedRadius >= geometry.outerMultiple) {
        return evaluation;
    }

    const double degradation = std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0);
    const double retentionScale = std::max(1.0 - degradation, 0.0);
    // Scale grazing crater vertical relief proportionally to the semi-minor axis b / R_rim so crossrange walls keep
    // the exact circular angle of repose (eliminating 1.53x bathtub oversteepening) while preserving exact 2D volume.
    const double obliqueDepthScale =
        geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0;
    const double effectiveExcavation =
        static_cast<double>(crater.excavationDepthMeters) * retentionScale * obliqueDepthScale;
    const double effectiveRim = static_cast<double>(crater.rimHeightMeters) * retentionScale * obliqueDepthScale;
    const double effectiveUplift =
        static_cast<double>(crater.centralUpliftHeightMeters) * retentionScale * obliqueDepthScale;
    const double burialFill = std::max(static_cast<double>(crater.burialFillMeters), 0.0);
    if (burialFill >= effectiveExcavation + effectiveRim) {
        return evaluation;
    }

    const double complexity = std::clamp(static_cast<double>(crater.complexityBlend), 0.0, 1.0);
    const double peakRingBlend =
        computePeakRingBlend(2.0 * geometry.rimRadiusMeters, surfaceGravityMetersPerSecondSquared);
    double rawFreshHeight = 0.0;
    double rawFreshDerivativeByNormalized = 0.0;
    evaluateFreshCraterRawProfile(ellipticalNormalizedRadius, effectiveExcavation, effectiveRim, effectiveUplift,
                                  complexity, peakRingBlend, geometry.outerMultiple, rawFreshHeight,
                                  rawFreshDerivativeByNormalized);

    double modulatedFreshHeight = rawFreshHeight;
    double derivativeByEllipticalRadius = rawFreshDerivativeByNormalized;
    double derivativeByEllipticalAngle = 0.0;
    double effectiveEjectaModulation = 1.0;

    if (geometry.isOblique && ellipticalNormalizedRadius > obliqueEjectaModulationBlendStart) {
        const double inverseEllipticalRadius = 1.0 / ellipticalNormalizedRadius;
        const double cosineAngle = normalizedAlong * inverseEllipticalRadius;
        const double sineAngle = normalizedCross * inverseEllipticalRadius;
        const double cosineTwiceAngle = cosineAngle * cosineAngle - sineAngle * sineAngle;
        const double sineTwiceAngle = 2.0 * cosineAngle * sineAngle;

        const double harmonicDelta = geometry.harmonics.dipoleCoefficient * cosineAngle -
                                     geometry.harmonics.quadrupoleCoefficient * cosineTwiceAngle;
        const double harmonicAngleDerivative = -geometry.harmonics.dipoleCoefficient * sineAngle +
                                               2.0 * geometry.harmonics.quadrupoleCoefficient * sineTwiceAngle;

        double blendDerivativeByRadius = 0.0;
        const double blendWeight =
            evaluateQuinticSmoothstep(obliqueEjectaModulationBlendStart, obliqueEjectaModulationBlendEnd,
                                      ellipticalNormalizedRadius, &blendDerivativeByRadius);

        effectiveEjectaModulation = 1.0 + blendWeight * harmonicDelta;
        modulatedFreshHeight = rawFreshHeight * effectiveEjectaModulation;
        derivativeByEllipticalRadius = rawFreshDerivativeByNormalized * effectiveEjectaModulation +
                                       rawFreshHeight * blendDerivativeByRadius * harmonicDelta;
        derivativeByEllipticalAngle = rawFreshHeight * blendWeight * harmonicAngleDerivative;
    }

    double finalHeight = modulatedFreshHeight;
    double burialDerivativeMultiplier = 1.0;

    // C^1 continuous flood/mare embayment:
    // Stage 1 fills only the interior bowl (u < 1) from the floor upward with fillet vanishing linearly as
    // burialFill -> 0 and strictly bounded below the rim crest so u >= 1 is C^2 untouched (zero outer-edge jump).
    // Stage 2 submerges the rim & ejecta smoothly below excessSheetAboveDatum with compact-support smooth-max whose
    // half-width is strictly < excessSheetAboveDatum so height and slope vanish identically near u == outerMultiple.
    if (burialFill > 0.0) {
        const double totalRelief = effectiveExcavation + effectiveRim;
        const double baseFilletScale = 0.025 * totalRelief;
        const double floodedFloorElevation = std::min(0.0, -effectiveExcavation + burialFill);
        const double excessSheetAboveDatum = std::max(0.0, burialFill - effectiveExcavation);

        double filledHeight = finalHeight;
        double filledMultiplier = 1.0;
        if (ellipticalNormalizedRadius < 1.0) {
            const double floorFillet =
                std::min({baseFilletScale, 0.35 * burialFill, std::max(0.35 * effectiveRim, 0.0)});
            evaluateCompactSmoothMaximum(finalHeight, 1.0, floodedFloorElevation, floorFillet, filledHeight,
                                         filledMultiplier);
        }

        if (excessSheetAboveDatum > 0.0) {
            const double remainingProtrusion = std::max(0.0, effectiveRim - excessSheetAboveDatum);
            const double submergenceFillet =
                std::min({baseFilletScale, 0.35 * excessSheetAboveDatum, 0.45 * remainingProtrusion});
            evaluateCompactSmoothMaximum(filledHeight - excessSheetAboveDatum, filledMultiplier, 0.0, submergenceFillet,
                                         finalHeight, burialDerivativeMultiplier);
        } else {
            finalHeight = filledHeight;
            burialDerivativeMultiplier = filledMultiplier;
        }
    }

    const double finalDerivativeByEllipticalRadius = derivativeByEllipticalRadius * burialDerivativeMultiplier;
    const double finalDerivativeByEllipticalAngle = derivativeByEllipticalAngle * burialDerivativeMultiplier;

    double downrangeSlope = 0.0;
    double crossrangeSlope = 0.0;
    double radialSlope = 0.0;
    if (ellipticalNormalizedRadius > 1.0e-12) {
        const double inverseEllipticalRadius = 1.0 / ellipticalNormalizedRadius;
        const double inverseEllipticalRadiusSquared = inverseEllipticalRadius * inverseEllipticalRadius;
        downrangeSlope = (finalDerivativeByEllipticalRadius * (normalizedAlong * inverseEllipticalRadius) -
                          finalDerivativeByEllipticalAngle * (normalizedCross * inverseEllipticalRadiusSquared)) /
                         geometry.semiMajorAxisMeters;
        crossrangeSlope = (finalDerivativeByEllipticalRadius * (normalizedCross * inverseEllipticalRadius) +
                           finalDerivativeByEllipticalAngle * (normalizedAlong * inverseEllipticalRadiusSquared)) /
                          geometry.semiMinorAxisMeters;
        const double physicalRadialDistance = std::hypot(downrangeMeters, crossrangeMeters);
        if (physicalRadialDistance > 1.0e-12) {
            radialSlope =
                (downrangeMeters * downrangeSlope + crossrangeMeters * crossrangeSlope) / physicalRadialDistance;
        }
    }

    const double freshness = std::max(1.0 - degradation, 0.0);
    const double burialExposure =
        std::clamp(1.0 - burialFill / std::max(effectiveExcavation + effectiveRim, 1.0), 0.0, 1.0);
    evaluation.elevationDeltaMeters = finalHeight;
    evaluation.radialSlopeMetersPerMeter = radialSlope;
    evaluation.downrangeSlopeMetersPerMeter = downrangeSlope;
    evaluation.crossrangeSlopeMetersPerMeter = crossrangeSlope;
    evaluation.excavationDepthMeters = std::max(0.0, -finalHeight);

    // Smooth C^1 inner-rim ramp (0.84..1.08 R) eliminates coarse-grid binary-step aliasing and fades ejecta cleanly
    // with tectonic degradation and volcanic burial (finalHeight already carries effectiveEjectaModulation).
    const double ejectaRamp = evaluateCubicSmoothstep(
        ejectaThicknessRampStartNormalizedRadius, ejectaThicknessRampEndNormalizedRadius, ellipticalNormalizedRadius);
    evaluation.ejectaThicknessMeters =
        (finalHeight > 0.0) ? (finalHeight * ejectaRamp * freshness * burialExposure) : 0.0;

    // Strictly optical surface breccia reflectance/roughness boost (never written into full-lithosphere tectonic
    // plasticDamage; through-lithosphere cracking is gated exclusively by O'Neill et al. 2017 in BolideImpactPhysics).
    const double outerFade = evaluateQuinticTaper(
        std::clamp((ellipticalNormalizedRadius - 1.0) / std::max(geometry.outerMultiple - 1.0, 1.0e-6), 0.0, 1.0));
    const double rimAndEjectaFocus =
        ellipticalNormalizedRadius >= 0.78
            ? (evaluateCubicSmoothstep(0.78, 1.0, ellipticalNormalizedRadius) * outerFade * effectiveEjectaModulation)
            : 0.0;
    const double upliftFocus =
        effectiveUplift > 0.0 ? (0.55 * (1.0 - evaluateCubicSmoothstep(0.0, 0.45, ellipticalNormalizedRadius))) : 0.0;
    evaluation.brecciaDamageBoost =
        std::clamp(freshness * burialExposure * (0.88 * rimAndEjectaFocus + upliftFocus), 0.0, 0.95);

    if (ellipticalNormalizedRadius < 0.98 && burialExposure > 0.15) {
        const double innerBand = evaluateCubicSmoothstep(0.35, 0.65, ellipticalNormalizedRadius) *
                                 (1.0 - evaluateCubicSmoothstep(0.88, 0.98, ellipticalNormalizedRadius));
        evaluation.wallTalusFraction = std::clamp(innerBand * burialExposure * (0.55 + 0.35 * degradation), 0.0, 1.0);
    }
    return evaluation;
}

[[nodiscard]] inline CraterProfileEvaluation evaluateObliqueImpactCraterProfile(
    const ImpactCraterRecord& crater, double downrangeMeters, double crossrangeMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    const PreparedObliqueCraterGeometry geometry = prepareObliqueCraterGeometry(crater);
    return evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry, downrangeMeters, crossrangeMeters,
                                                          surfaceGravityMetersPerSecondSquared);
}

// Evaluates crater profile along the downrange axis (radialDistanceMeters, 0); exact circular profile for theta >= 45
// deg.
[[nodiscard]] inline CraterProfileEvaluation evaluateImpactCraterProfile(
    const ImpactCraterRecord& crater, double radialDistanceMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    return evaluateObliqueImpactCraterProfile(crater, radialDistanceMeters, 0.0, surfaceGravityMetersPerSecondSquared);
}

} // namespace derivean::simulation::crustalImpacts
