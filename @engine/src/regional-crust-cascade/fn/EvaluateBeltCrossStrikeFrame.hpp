#pragma once

#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::regionalCrustCascade {

struct TangentFluxVector2D {
    double fluxSquareMetersA = 0.0;
    double fluxSquareMetersB = 0.0;
};

struct BeltCrossStrikeFrame2D {
    double offsetFromCrestAxisA = 0.0;
    double offsetFromCrestAxisB = 0.0;
    double acrossAxisUnitA = 1.0;
    double acrossAxisUnitB = 0.0;
    double isotropicBlend = 0.0;
    double crestActivation = 0.0;
    double dimensionNormalization = 1.0;
    bool active = false;
};

[[nodiscard]] inline double evaluateDirectionalCurvature2D(double unitA, double unitB,
                                                           const SmoothScalarJet2D& jet) noexcept {
    return unitA * unitA * jet.hessianAxisAA + 2.0 * unitA * unitB * jet.hessianAxisAB +
           unitB * unitB * jet.hessianAxisBB;
}

// Singularity-free log-Hessian wide-belt cross-strike coordinate frame. For any Gaussian tectonic activity belt
// A(s) = A_0 exp(-s^2 / (2 sigma^2)), the log-curvature denominator (-A'' + (A')^2 / A) equals A / sigma^2 identically
// across the entire 15-65 km mountain-belt / rift flank (avoiding inflection blow-up) while remaining strictly inactive
// on uniform flat plains and pure linear ramps (where -lambda_min == 0).
[[nodiscard]] inline BeltCrossStrikeFrame2D evaluateBeltCrossStrikeFrame2D(const SmoothScalarJet2D& activityJet,
                                                                           double planetRadiusMeters) noexcept {
    BeltCrossStrikeFrame2D frame{};
    if (!(activityJet.value > 1.0e-4)) {
        return frame;
    }

    const double trace = activityJet.hessianAxisAA + activityJet.hessianAxisBB;
    const double halfDifference = 0.5 * (activityJet.hessianAxisAA - activityJet.hessianAxisBB);
    const double eigenvalueRadius = std::hypot(halfDifference, activityJet.hessianAxisAB);
    const double minimumEigenvalue = 0.5 * trace - eigenvalueRadius;
    const double maximumEigenvalue = 0.5 * trace + eigenvalueRadius;

    const double acrossCrestCurvature = std::max(0.0, -minimumEigenvalue);
    const double alongCrestCurvature = std::max(0.0, -maximumEigenvalue);
    const double curvatureFloor = 2.0 * activityJet.value / (planetRadiusMeters * planetRadiusMeters);
    if (!(acrossCrestCurvature > 1.0e-3 * curvatureFloor)) {
        return frame;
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
    const double safeValue = std::max(activityJet.value, 1.0e-5);
    const double logAcrossCurvature = acrossCrestCurvature + (gradientAlongMinimum * gradientAlongMinimum) / safeValue;
    const double gradientLengthSquared =
        activityJet.gradientAxisA * activityJet.gradientAxisA + activityJet.gradientAxisB * activityJet.gradientAxisB;
    const double logIsotropicCurvature = acrossCrestCurvature + gradientLengthSquared / safeValue;

    const double acrossDistanceMeters = -gradientAlongMinimum / logAcrossCurvature;
    const double isotropicOffsetA = -activityJet.gradientAxisA / logIsotropicCurvature;
    const double isotropicOffsetB = -activityJet.gradientAxisB / logIsotropicCurvature;

    const double curvatureRatio = acrossCrestCurvature / (2.0 * curvatureFloor);
    const double curvatureRatioSquared = curvatureRatio * curvatureRatio;
    const double curvatureRatioFourth = curvatureRatioSquared * curvatureRatioSquared;

    frame.offsetFromCrestAxisA =
        (1.0 - isotropicBlend) * acrossDistanceMeters * minimumEigenvectorA + isotropicBlend * isotropicOffsetA;
    frame.offsetFromCrestAxisB =
        (1.0 - isotropicBlend) * acrossDistanceMeters * minimumEigenvectorB + isotropicBlend * isotropicOffsetB;
    frame.acrossAxisUnitA = minimumEigenvectorA;
    frame.acrossAxisUnitB = minimumEigenvectorB;
    frame.isotropicBlend = isotropicBlend;
    frame.crestActivation = curvatureRatioFourth / (1.0 + curvatureRatioFourth);
    frame.dimensionNormalization = 1.0 + isotropicBlend;
    frame.active = true;
    return frame;
}

// Sign-invariant orthogonal projection of a 2D rock-strength fabric gradient onto the belt cross-strike axis (invariant
// to eigenvector sign flip e -> -e), producing natural salient/recess strike curvature and en-echelon relay ramps.
inline void projectSignInvariantFabricBend2D(double gradientA, double gradientB, const BeltCrossStrikeFrame2D& frame,
                                             double& bendAxisAOut, double& bendAxisBOut) noexcept {
    const double alongAcross = gradientA * frame.acrossAxisUnitA + gradientB * frame.acrossAxisUnitB;
    bendAxisAOut =
        (1.0 - frame.isotropicBlend) * alongAcross * frame.acrossAxisUnitA + frame.isotropicBlend * gradientA;
    bendAxisBOut =
        (1.0 - frame.isotropicBlend) * alongAcross * frame.acrossAxisUnitB + frame.isotropicBlend * gradientB;
}

} // namespace derivean::engine::regionalCrustCascade
