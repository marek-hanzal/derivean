#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/CraterProfileEvaluation.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"

namespace derivean::simulation::crustalImpacts {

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
[[nodiscard]] CraterProfileEvaluation evaluateObliqueImpactCraterProfileWithGeometry(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    bool computeTangentSlopes = true, bool elevationOnly = false) noexcept;

[[nodiscard]] CraterProfileEvaluation evaluateObliqueImpactCraterProfile(
    const ImpactCraterRecord& crater, double downrangeMeters, double crossrangeMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept;

// Evaluates crater profile along the downrange axis (radialDistanceMeters, 0); exact circular profile for theta >= 45
// deg.
[[nodiscard]] CraterProfileEvaluation evaluateImpactCraterProfile(
    const ImpactCraterRecord& crater, double radialDistanceMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::crustalImpacts
