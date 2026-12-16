#pragma once

#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::regionalCrustCascade {

struct RidgeOffsetEstimate {
    double offsetFromCrestAxisA = 0.0;
    double offsetFromCrestAxisB = 0.0;
    double crestActivation = 0.0;
    double dimensionNormalization = 1.0;
    bool active = false;
};

// Computes singularity-free signed perpendicular offset in meters from a continuous 1D ridge or 2D peak of a smooth
// tectonic activity field via 2x2 Hessian eigen-projection (zero periodic functions, exact zero on constant or linear
// fields, zero pinch-off at along-strike saddles).
[[nodiscard]] inline RidgeOffsetEstimate evaluateRidgeOffsetEstimate(const SmoothScalarJet2D& activityJet,
                                                                     double planetRadiusMeters) noexcept {
    RidgeOffsetEstimate estimate{};
    if (!(activityJet.value > 1.0e-4)) {
        return estimate;
    }

    const double trace = activityJet.hessianAxisAA + activityJet.hessianAxisBB;
    const double halfDifference = 0.5 * (activityJet.hessianAxisAA - activityJet.hessianAxisBB);
    const double eigenvalueRadius = std::hypot(halfDifference, activityJet.hessianAxisAB);
    const double minimumEigenvalue = 0.5 * trace - eigenvalueRadius;
    const double maximumEigenvalue = 0.5 * trace + eigenvalueRadius;

    const double acrossCrestCurvature = std::max(0.0, -minimumEigenvalue);
    const double alongCrestCurvature = std::max(0.0, -maximumEigenvalue);
    const double curvatureFloor = 2.0 * activityJet.value / (planetRadiusMeters * planetRadiusMeters);
    if (!(acrossCrestCurvature > 0.05 * curvatureFloor)) {
        return estimate;
    }

    double minimumEigenvectorA = 1.0;
    double minimumEigenvectorB = 0.0;
    if (eigenvalueRadius > 1.0e-18) {
        if (halfDifference >= 0.0) {
            minimumEigenvectorA = -activityJet.hessianAxisAB;
            minimumEigenvectorB = eigenvalueRadius + halfDifference;
        } else {
            minimumEigenvectorA = eigenvalueRadius - halfDifference;
            minimumEigenvectorB = -activityJet.hessianAxisAB;
        }
        const double vectorLength = std::hypot(minimumEigenvectorA, minimumEigenvectorB);
        if (vectorLength > 1.0e-18) {
            minimumEigenvectorA /= vectorLength;
            minimumEigenvectorB /= vectorLength;
        }
    }

    const double isotropicRatio = std::clamp(alongCrestCurvature / acrossCrestCurvature, 0.0, 1.0);
    const double isotropicBlend = isotropicRatio * isotropicRatio;
    const double gradientAlongMinimum =
        activityJet.gradientAxisA * minimumEigenvectorA + activityJet.gradientAxisB * minimumEigenvectorB;
    const double projectedGradientA = (1.0 - isotropicBlend) * gradientAlongMinimum * minimumEigenvectorA +
                                      isotropicBlend * activityJet.gradientAxisA;
    const double projectedGradientB = (1.0 - isotropicBlend) * gradientAlongMinimum * minimumEigenvectorB +
                                      isotropicBlend * activityJet.gradientAxisB;
    const double inverseCurvature = 1.0 / acrossCrestCurvature;

    const double curvatureRatio = acrossCrestCurvature / (2.0 * curvatureFloor);
    const double curvatureRatioSquared = curvatureRatio * curvatureRatio;
    const double curvatureRatioFourth = curvatureRatioSquared * curvatureRatioSquared;
    estimate.offsetFromCrestAxisA = -projectedGradientA * inverseCurvature;
    estimate.offsetFromCrestAxisB = -projectedGradientB * inverseCurvature;
    estimate.crestActivation = curvatureRatioFourth / (1.0 + curvatureRatioFourth);
    estimate.dimensionNormalization = 1.0 + isotropicBlend;
    estimate.active = true;
    return estimate;
}

// Dual 2x2 Hessian eigen-projection for concave-up topographic valleys and tectonic basins (maximum eigenvalue > 0).
// Strictly inactive on flat plains, constant slopes, and convex ridges/domes.
[[nodiscard]] inline RidgeOffsetEstimate evaluateValleyOffsetEstimate(const SmoothScalarJet2D& elevationJet,
                                                                      double cellSpacingMeters) noexcept {
    RidgeOffsetEstimate estimate{};
    const double safeSpacing = std::max(cellSpacingMeters, 1'000.0);
    const double trace = elevationJet.hessianAxisAA + elevationJet.hessianAxisBB;
    const double halfDifference = 0.5 * (elevationJet.hessianAxisAA - elevationJet.hessianAxisBB);
    const double eigenvalueRadius = std::hypot(halfDifference, elevationJet.hessianAxisAB);
    const double maximumEigenvalue = 0.5 * trace + eigenvalueRadius;
    const double minimumEigenvalue = 0.5 * trace - eigenvalueRadius;

    const double acrossValleyCurvature = std::max(0.0, maximumEigenvalue);
    const double alongValleyCurvature = std::max(0.0, minimumEigenvalue);
    const double referenceCurvature = 40.0 / (safeSpacing * safeSpacing);
    if (!(acrossValleyCurvature > 0.05 * referenceCurvature)) {
        return estimate;
    }

    double maximumEigenvectorA = 1.0;
    double maximumEigenvectorB = 0.0;
    if (eigenvalueRadius > 1.0e-18) {
        if (halfDifference >= 0.0) {
            maximumEigenvectorA = eigenvalueRadius + halfDifference;
            maximumEigenvectorB = elevationJet.hessianAxisAB;
        } else {
            maximumEigenvectorA = elevationJet.hessianAxisAB;
            maximumEigenvectorB = eigenvalueRadius - halfDifference;
        }
        const double vectorLength = std::hypot(maximumEigenvectorA, maximumEigenvectorB);
        if (vectorLength > 1.0e-18) {
            maximumEigenvectorA /= vectorLength;
            maximumEigenvectorB /= vectorLength;
        }
    }

    const double isotropicRatio = std::clamp(alongValleyCurvature / acrossValleyCurvature, 0.0, 1.0);
    const double isotropicBlend = isotropicRatio * isotropicRatio;
    const double gradientAlongMaximum =
        elevationJet.gradientAxisA * maximumEigenvectorA + elevationJet.gradientAxisB * maximumEigenvectorB;
    const double projectedGradientA = (1.0 - isotropicBlend) * gradientAlongMaximum * maximumEigenvectorA +
                                      isotropicBlend * elevationJet.gradientAxisA;
    const double projectedGradientB = (1.0 - isotropicBlend) * gradientAlongMaximum * maximumEigenvectorB +
                                      isotropicBlend * elevationJet.gradientAxisB;
    const double inverseCurvature = 1.0 / acrossValleyCurvature;

    const double curvatureRatio = acrossValleyCurvature / referenceCurvature;
    const double curvatureRatioSquared = curvatureRatio * curvatureRatio;
    estimate.offsetFromCrestAxisA = projectedGradientA * inverseCurvature;
    estimate.offsetFromCrestAxisB = projectedGradientB * inverseCurvature;
    estimate.crestActivation = curvatureRatioSquared / (1.0 + curvatureRatioSquared);
    estimate.dimensionNormalization = 1.0 + isotropicBlend;
    estimate.active = true;
    return estimate;
}

// Smooth permanent L_surface structural escarpment activity in [0, 1] so real crustal fault scarps and mountain fronts
// persist permanently on airless dry planets even after tectonic strain slows down, while staying strictly 0.0 on flat
// spheres and uniform flood sheets.
[[nodiscard]] inline double evaluateStructuralEscarpmentActivity(const SmoothVoronoiBrittleFieldEvaluation& evaluation,
                                                                 double localElevationJumpMeters,
                                                                 double cellSpacingMeters) noexcept {
    const double elevationStepExcess = std::max(0.0, localElevationJumpMeters - 35.0);
    const double elevationStepRatio = elevationStepExcess / 100.0;
    const double elevationStepActivity =
        (elevationStepRatio * elevationStepRatio) / (1.0 + elevationStepRatio * elevationStepRatio);
    const double localThicknessJumpMeters =
        std::hypot(evaluation.crustalThicknessGradientAxisA, evaluation.crustalThicknessGradientAxisB) *
        cellSpacingMeters;
    const double thicknessStepExcess = std::max(0.0, localThicknessJumpMeters - 300.0);
    const double thicknessStepRatio = thicknessStepExcess / 900.0;
    const double thicknessStepActivity =
        (thicknessStepRatio * thicknessStepRatio) / (1.0 + thicknessStepRatio * thicknessStepRatio);
    const double structuralActivity = 1.0 - (1.0 - elevationStepActivity) * (1.0 - 0.75 * thicknessStepActivity);
    return 1.0 - (1.0 - evaluation.escarpmentActivity) * (1.0 - structuralActivity);
}

// Continuous world-fixed geological fracture & topographic valley conduit affinity in [0, 1].
// Combines curved rift axes, curved fault scarp inflections, curved convergent sutures, and concave topographic valley
// thalwegs (zero straight boxes, zero ellipses, zero periodic waves; exact 0.0 on uniform flat/planar fields).
[[nodiscard]] inline double evaluateContinuousFieldConduitAffinity(
    const SmoothVoronoiBrittleFieldEvaluation& evaluation, double cellSpacingMeters, double planetRadiusMeters,
    double featureWidthMeters) noexcept {
    const double safeWidth = std::max(featureWidthMeters, 300.0);
    const double inverseWidthSquared = 1.0 / (safeWidth * safeWidth);

    double riftAffinity = 0.0;
    const auto riftEstimate = evaluateRidgeOffsetEstimate(evaluation.riftActivity, planetRadiusMeters);
    if (riftEstimate.active) {
        const double distanceSquared = riftEstimate.offsetFromCrestAxisA * riftEstimate.offsetFromCrestAxisA +
                                       riftEstimate.offsetFromCrestAxisB * riftEstimate.offsetFromCrestAxisB;
        const double normalizedSquared = distanceSquared * inverseWidthSquared;
        if (normalizedSquared < 40.0) {
            const double locatorRamp = std::clamp((evaluation.riftActivity.value - 1.0e-4) / 2.0e-3, 0.0, 1.0);
            const double smoothLocatorGate = locatorRamp * locatorRamp * (3.0 - 2.0 * locatorRamp);
            riftAffinity = std::clamp(evaluation.riftThrowActivity, 0.0, 1.0) * smoothLocatorGate *
                           riftEstimate.crestActivation * std::exp(-0.5 * normalizedSquared);
        }
    }

    double sutureAffinity = 0.0;
    const auto compressionEstimate = evaluateRidgeOffsetEstimate(evaluation.compressionActivity, planetRadiusMeters);
    if (compressionEstimate.active) {
        const double distanceSquared =
            compressionEstimate.offsetFromCrestAxisA * compressionEstimate.offsetFromCrestAxisA +
            compressionEstimate.offsetFromCrestAxisB * compressionEstimate.offsetFromCrestAxisB;
        const double normalizedSquared = distanceSquared * inverseWidthSquared;
        if (normalizedSquared < 40.0) {
            const double locatorRamp = std::clamp((evaluation.compressionActivity.value - 1.0e-4) / 2.0e-3, 0.0, 1.0);
            const double smoothLocatorGate = locatorRamp * locatorRamp * (3.0 - 2.0 * locatorRamp);
            sutureAffinity = std::clamp(evaluation.compressionThrowActivity, 0.0, 1.0) * smoothLocatorGate *
                             compressionEstimate.crestActivation * std::exp(-0.5 * normalizedSquared);
        }
    }

    double scarpAffinity = 0.0;
    const double elevationSlopeMagnitude =
        std::hypot(evaluation.elevation.gradientAxisA, evaluation.elevation.gradientAxisB);
    const double localElevationJumpMeters = elevationSlopeMagnitude * cellSpacingMeters;
    if (localElevationJumpMeters > 5.0) {
        const double effectiveActivity =
            evaluateStructuralEscarpmentActivity(evaluation, localElevationJumpMeters, cellSpacingMeters);
        if (effectiveActivity > 1.0e-4) {
            const double uphillUnitA = evaluation.elevation.gradientAxisA / elevationSlopeMagnitude;
            const double uphillUnitB = evaluation.elevation.gradientAxisB / elevationSlopeMagnitude;
            const double curvatureAlongSlope = uphillUnitA * uphillUnitA * evaluation.elevation.hessianAxisAA +
                                               2.0 * uphillUnitA * uphillUnitB * evaluation.elevation.hessianAxisAB +
                                               uphillUnitB * uphillUnitB * evaluation.elevation.hessianAxisBB;
            const double focusScaleMeters = (0.30 * cellSpacingMeters * cellSpacingMeters) / safeWidth;
            const double inflectionRatio = (focusScaleMeters * curvatureAlongSlope) / elevationSlopeMagnitude;
            const double inflectionRatioSquared = inflectionRatio * inflectionRatio;
            if (inflectionRatioSquared < 40.0) {
                const double reliefActivation = localElevationJumpMeters / (localElevationJumpMeters + 90.0);
                scarpAffinity = effectiveActivity * reliefActivation * std::exp(-0.5 * inflectionRatioSquared);
            }
        }
    }

    double valleyAffinity = 0.0;
    const auto valleyEstimate = evaluateValleyOffsetEstimate(evaluation.elevation, cellSpacingMeters);
    if (valleyEstimate.active) {
        const double distanceSquared = valleyEstimate.offsetFromCrestAxisA * valleyEstimate.offsetFromCrestAxisA +
                                       valleyEstimate.offsetFromCrestAxisB * valleyEstimate.offsetFromCrestAxisB;
        const double valleyWidth = std::max(safeWidth * 1.25, 0.05 * cellSpacingMeters);
        const double normalizedSquared = distanceSquared / (valleyWidth * valleyWidth);
        if (normalizedSquared < 40.0) {
            valleyAffinity = valleyEstimate.crestActivation * std::exp(-0.5 * normalizedSquared);
        }
    }

    return 1.0 - (1.0 - riftAffinity) * (1.0 - 0.85 * scarpAffinity) * (1.0 - 0.75 * sutureAffinity) *
                     (1.0 - 0.85 * valleyAffinity);
}

} // namespace derivean::engine::regionalCrustCascade
