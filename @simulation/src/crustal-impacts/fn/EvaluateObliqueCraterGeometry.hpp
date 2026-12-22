#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ObliqueEjectaHarmonicCoefficients.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts {

// Exact Shoemaker (1962) inverse CDF for isotropic incoming impact angles p(theta) = sin(2*theta) on (0, pi/2),
// yielding ~6.7% grazing impacts below 15 degrees and median 45 degrees.
[[nodiscard]] inline double sampleShoemakerImpactAngleRadians(double uniformUnitSample) noexcept {
    const double clampedUniform = std::clamp(uniformUnitSample, 1.0e-6, 1.0 - 1.0e-6);
    return 0.5 * std::acos(std::clamp(1.0 - 2.0 * clampedUniform, -1.0, 1.0));
}

// Smooth C^2 grazing crater elongation (Gault & Wedekind 1978; Herrick & Forsberg-Taylor 2003; Collins et al. 2011):
// 1.0 for theta >= 15 deg, rising quintically up to 2.35x for simple grazing craters and circularized gently by
// gravity collapse for complex craters (<= 2.01x, strictly <= 2.5x).
[[nodiscard]] inline double computeObliqueCraterAspectRatio(double impactAngleRadians,
                                                            double complexityBlend = 0.0) noexcept {
    if (!(impactAngleRadians < grazingEllipticityThresholdRadians)) {
        return 1.0;
    }
    const double grazingFraction = (grazingEllipticityThresholdRadians - impactAngleRadians) /
                                   (grazingEllipticityThresholdRadians - ultraGrazingReferenceAngleRadians);
    const double complexityAttenuation = 1.0 - 0.25 * std::clamp(complexityBlend, 0.0, 1.0);
    return 1.0 + maximumGrazingAspectRatioExcess * complexityAttenuation *
                     evaluateQuinticSmoothstep(0.0, 1.0, grazingFraction);
}

[[nodiscard]] inline double computeObliqueCraterSemiMajorFactor(double impactAngleRadians,
                                                                double complexityBlend = 0.0) noexcept {
    return impactAngleRadians < grazingEllipticityThresholdRadians
               ? std::sqrt(computeObliqueCraterAspectRatio(impactAngleRadians, complexityBlend))
               : 1.0;
}

[[nodiscard]] inline double computeMaximumObliqueBoundingRadiusFactor() noexcept {
    return std::sqrt(1.0 + maximumGrazingAspectRatioExcess);
}

// Smooth C^2 azimuthal ejecta harmonic coefficients c_1(theta) (downrange lobe / uprange forbidden zone) and
// c_2(theta) (lateral Gault & Wedekind butterfly wings), strictly bounded so M(angle, theta) > 0 everywhere and
// its 2*pi azimuthal average equals 1.0 analytically to machine precision.
[[nodiscard]] ObliqueEjectaHarmonicCoefficients computeObliqueEjectaHarmonicCoefficients(
    double impactAngleRadians) noexcept;

// Evaluates unit-mean azimuthal ejecta modulation M(angle, theta) = 1 + c_1 * cos(angle) - c_2 * cos(2 * angle).
[[nodiscard]] double evaluateObliqueEjectaAzimuthalModulation(double azimuthFromDownrangeRadians,
                                                              double impactAngleRadians) noexcept;

[[nodiscard]] inline double computeCraterMaximumBoundingRadiusMeters(const ImpactCraterRecord& crater) noexcept {
    const double rimRadiusMeters = static_cast<double>(crater.rimRadiusMeters);
    if (!(rimRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double complexityBlend = std::clamp(static_cast<double>(crater.complexityBlend), 0.0, 1.0);
    const double outerMultiple = computeEjectaOuterRadiusMultiple(complexityBlend);
    const double semiMajorFactor =
        computeObliqueCraterSemiMajorFactor(static_cast<double>(crater.impactAngleRadians), complexityBlend);
    return rimRadiusMeters * semiMajorFactor * outerMultiple;
}

void computeImpactDownrangeAxes(const core::Vector3Double& centerDirection, double impactAzimuthRadians,
                                core::Vector3Double& downrangeAxisOut, core::Vector3Double& crossrangeAxisOut) noexcept;

// Parallel-transports a tangent vector from fromCenterDirection to toCenterDirection along the minimal great-circle
// rotation (exact isometry preserving norm and orthogonality to the sphere normal).
[[nodiscard]] core::Vector3Double parallelTransportTangentVector(const core::Vector3Double& fromCenterDirection,
                                                                 const core::Vector3Double& toCenterDirection,
                                                                 const core::Vector3Double& tangentVector) noexcept;

// Smoothly parallel-transports an impact azimuth across plate drift on the sphere, staying continuous across poles.
[[nodiscard]] double transportImpactAzimuthRadians(const core::Vector3Double& fromCenterDirection,
                                                   const core::Vector3Double& toCenterDirection,
                                                   double fromAzimuthRadians) noexcept;

[[nodiscard]] PreparedObliqueCraterGeometry prepareObliqueCraterGeometry(
    const ImpactCraterRecord& crater,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::crustalImpacts
