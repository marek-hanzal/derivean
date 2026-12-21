// Cohesive oblique crater geometry helper (264 lines): owns Shoemaker (1962) impact-angle sampling, grazing
// ellipticity and azimuthal ejecta harmonics, parallel azimuth transport, and prepared geometry/aftermath scalars.
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ObliqueEjectaHarmonicCoefficients.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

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
[[nodiscard]] inline ObliqueEjectaHarmonicCoefficients computeObliqueEjectaHarmonicCoefficients(
    double impactAngleRadians) noexcept {
    if (!(impactAngleRadians < obliqueEjectaThresholdRadians)) {
        return {};
    }
    const double downrangeProgress =
        evaluateQuinticSmoothstep(0.0, 1.0,
                                  (obliqueEjectaThresholdRadians - impactAngleRadians) /
                                      (obliqueEjectaThresholdRadians - obliqueDownrangePeakAngleRadians));
    const double wingOnsetProgress =
        evaluateQuinticSmoothstep(0.0, 1.0,
                                  (obliqueWingOnsetAngleRadians - impactAngleRadians) /
                                      (obliqueWingOnsetAngleRadians - grazingEllipticityThresholdRadians));
    const double grazingProgress =
        evaluateQuinticSmoothstep(0.0, 1.0,
                                  (grazingEllipticityThresholdRadians - impactAngleRadians) /
                                      (grazingEllipticityThresholdRadians - ultraGrazingReferenceAngleRadians));

    double dipole =
        obliqueDownrangeDipoleAmplitude * downrangeProgress - grazingDipoleReductionAmplitude * grazingProgress;
    double quadrupole =
        obliqueWingQuadrupoleBaseAmplitude * wingOnsetProgress + grazingButterflyQuadrupoleExcess * grazingProgress;

    const double coefficientSum = std::abs(dipole) + std::abs(quadrupole);
    if (coefficientSum > maximumObliqueHarmonicCoefficientSum && coefficientSum > 0.0) {
        const double scale = maximumObliqueHarmonicCoefficientSum / coefficientSum;
        dipole *= scale;
        quadrupole *= scale;
    }
    return ObliqueEjectaHarmonicCoefficients{
        .dipoleCoefficient = dipole,
        .quadrupoleCoefficient = quadrupole,
    };
}

// Evaluates unit-mean azimuthal ejecta modulation M(angle, theta) = 1 + c_1 * cos(angle) - c_2 * cos(2 * angle).
[[nodiscard]] inline double evaluateObliqueEjectaAzimuthalModulation(double azimuthFromDownrangeRadians,
                                                                     double impactAngleRadians) noexcept {
    const auto harmonics = computeObliqueEjectaHarmonicCoefficients(impactAngleRadians);
    if (harmonics.dipoleCoefficient == 0.0 && harmonics.quadrupoleCoefficient == 0.0) {
        return 1.0;
    }
    return 1.0 + harmonics.dipoleCoefficient * std::cos(azimuthFromDownrangeRadians) -
           harmonics.quadrupoleCoefficient * std::cos(2.0 * azimuthFromDownrangeRadians);
}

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

inline void computeImpactDownrangeAxes(const core::Vector3Double& centerDirection, double impactAzimuthRadians,
                                       core::Vector3Double& downrangeAxisOut,
                                       core::Vector3Double& crossrangeAxisOut) noexcept {
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(centerDirection, eastTangent, northTangent);
    const double cosineAzimuth = std::cos(impactAzimuthRadians);
    const double sineAzimuth = std::sin(impactAzimuthRadians);
    downrangeAxisOut =
        core::addVectors(core::scaleVector(eastTangent, cosineAzimuth), core::scaleVector(northTangent, sineAzimuth));
    crossrangeAxisOut =
        core::addVectors(core::scaleVector(eastTangent, -sineAzimuth), core::scaleVector(northTangent, cosineAzimuth));
}

// Parallel-transports a tangent vector from fromCenterDirection to toCenterDirection along the minimal great-circle
// rotation (exact isometry preserving norm and orthogonality to the sphere normal).
[[nodiscard]] inline core::Vector3Double parallelTransportTangentVector(
    const core::Vector3Double& fromCenterDirection, const core::Vector3Double& toCenterDirection,
    const core::Vector3Double& tangentVector) noexcept {
    const double onePlusCosine = 1.0 + core::computeDotProduct(fromCenterDirection, toCenterDirection);
    if (onePlusCosine <= 1.0e-10) {
        return core::projectOntoTangentPlane(tangentVector, toCenterDirection);
    }
    const double projectionOnDestination = core::computeDotProduct(tangentVector, toCenterDirection);
    const double scale = projectionOnDestination / onePlusCosine;
    return core::Vector3Double{
        tangentVector.coordinateX - scale * (fromCenterDirection.coordinateX + toCenterDirection.coordinateX),
        tangentVector.coordinateY - scale * (fromCenterDirection.coordinateY + toCenterDirection.coordinateY),
        tangentVector.coordinateZ - scale * (fromCenterDirection.coordinateZ + toCenterDirection.coordinateZ),
    };
}

// Smoothly parallel-transports an impact azimuth across plate drift on the sphere, staying continuous across poles.
[[nodiscard]] inline double transportImpactAzimuthRadians(const core::Vector3Double& fromCenterDirection,
                                                          const core::Vector3Double& toCenterDirection,
                                                          double fromAzimuthRadians) noexcept {
    const double deltaX = toCenterDirection.coordinateX - fromCenterDirection.coordinateX;
    const double deltaY = toCenterDirection.coordinateY - fromCenterDirection.coordinateY;
    const double deltaZ = toCenterDirection.coordinateZ - fromCenterDirection.coordinateZ;
    if ((deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ) <= 1.0e-24) {
        return fromAzimuthRadians;
    }
    core::Vector3Double fromDownrange{};
    core::Vector3Double fromCrossrange{};
    computeImpactDownrangeAxes(fromCenterDirection, fromAzimuthRadians, fromDownrange, fromCrossrange);
    const core::Vector3Double transported = core::normalizeVector(core::projectOntoTangentPlane(
        parallelTransportTangentVector(fromCenterDirection, toCenterDirection, fromDownrange), toCenterDirection));
    core::Vector3Double destinationEast{};
    core::Vector3Double destinationNorth{};
    core::computeLocalEastNorthTangents(toCenterDirection, destinationEast, destinationNorth);
    double destinationAzimuth = std::atan2(core::computeDotProduct(transported, destinationNorth),
                                           core::computeDotProduct(transported, destinationEast));
    if (destinationAzimuth < 0.0) {
        destinationAzimuth += 2.0 * std::numbers::pi;
    }
    return destinationAzimuth;
}

[[nodiscard]] inline PreparedObliqueCraterGeometry prepareObliqueCraterGeometry(
    const ImpactCraterRecord& crater,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    PreparedObliqueCraterGeometry prepared{};
    const double rimRadiusMeters = static_cast<double>(crater.rimRadiusMeters);
    if (!(rimRadiusMeters > 0.0)) {
        return prepared;
    }
    const core::Vector3Double rawCenter{
        static_cast<double>(crater.centerDirectionX),
        static_cast<double>(crater.centerDirectionY),
        static_cast<double>(crater.centerDirectionZ),
    };
    const double centerLengthSquared = core::computeVectorLengthSquared(rawCenter);
    prepared.centerDirection = centerLengthSquared > 1.0e-12
                                   ? core::scaleVector(rawCenter, 1.0 / std::sqrt(centerLengthSquared))
                                   : core::Vector3Double{0.0, 1.0, 0.0};

    const double impactAngleRadians = static_cast<double>(crater.impactAngleRadians);
    const double complexityBlend = std::clamp(static_cast<double>(crater.complexityBlend), 0.0, 1.0);
    prepared.rimRadiusMeters = rimRadiusMeters;
    prepared.inverseRimRadiusMeters = 1.0 / rimRadiusMeters;
    prepared.outerMultiple = computeEjectaOuterRadiusMultiple(complexityBlend);
    prepared.isOblique = impactAngleRadians < obliqueEjectaThresholdRadians;
    prepared.isElliptical = impactAngleRadians < grazingEllipticityThresholdRadians;

    const double semiMajorFactor =
        prepared.isElliptical ? computeObliqueCraterSemiMajorFactor(impactAngleRadians, complexityBlend) : 1.0;
    prepared.semiMajorAxisMeters = rimRadiusMeters * semiMajorFactor;
    prepared.semiMinorAxisMeters = rimRadiusMeters / semiMajorFactor;
    prepared.inverseSemiMajorAxisMeters = 1.0 / prepared.semiMajorAxisMeters;
    prepared.inverseSemiMinorAxisMeters = 1.0 / prepared.semiMinorAxisMeters;
    prepared.outerBoundingRadiusMeters = prepared.semiMajorAxisMeters * prepared.outerMultiple;
    prepared.warpOuterLimit = 0.94 * prepared.outerMultiple;
    prepared.inverseWarpOuterSpan = 1.0 / std::max(prepared.warpOuterLimit - 1.15, 0.45);
    prepared.inverseEjectaSpan = 1.0 / std::max(prepared.outerMultiple - 1.0, 1.0e-6);
    prepared.maximumBoulderDiameterMeters =
        std::min(ejectedBoulderMaximumDiameterCoefficient * std::pow(2.0 * rimRadiusMeters, 2.0 / 3.0),
                 ejectedBoulderMaximumRimRadiusFraction * rimRadiusMeters);

    const double degradation = std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0);
    const double freshness = std::max(1.0 - degradation, 0.0);
    const double obliqueDepthScale = prepared.isElliptical ? (prepared.semiMinorAxisMeters / rimRadiusMeters) : 1.0;
    const double effectiveExcavation =
        static_cast<double>(crater.excavationDepthMeters) * freshness * obliqueDepthScale;
    const double effectiveRim = static_cast<double>(crater.rimHeightMeters) * freshness * obliqueDepthScale;
    const double effectiveUplift =
        static_cast<double>(crater.centralUpliftHeightMeters) * freshness * obliqueDepthScale;
    const double burialFill = std::max(static_cast<double>(crater.burialFillMeters), 0.0);
    const double totalRelief = effectiveExcavation + effectiveRim;
    prepared.freshness = freshness;
    prepared.effectiveExcavationMeters = effectiveExcavation;
    prepared.effectiveRimMeters = effectiveRim;
    prepared.effectiveUpliftMeters = effectiveUplift;
    prepared.complexityBlend = complexityBlend;
    prepared.peakRingBlend = computePeakRingBlend(2.0 * rimRadiusMeters, surfaceGravityMetersPerSecondSquared);
    prepared.burialFillMeters = burialFill;
    prepared.totalReliefMeters = totalRelief;
    if (totalRelief > 0.0 && burialFill < totalRelief) {
        prepared.burialExposure = std::clamp(1.0 - burialFill / totalRelief, 0.0, 1.0);
        prepared.topCapFade = burialFill > 0.0 ? evaluateQuinticSmoothstep(0.0, std::max(0.25 * effectiveRim, 1.0e-6),
                                                                           totalRelief - burialFill)
                                               : 1.0;
        prepared.reliefExposure = freshness * prepared.topCapFade;
        prepared.opticalFreshness =
            freshness > 0.0 ? (prepared.burialExposure * (freshness >= 1.0 ? 1.0 : std::pow(freshness, 0.65))) : 0.0;
    }
    prepared.craterAftermathSeed = computeCraterAftermathSeed(crater);
    prepared.secondaryAftermathSeed =
        advanceDeterministicImpactHash(prepared.craterAftermathSeed ^ 0x6A09E667F3BCC909ULL);
    prepared.tertiaryAftermathSeed =
        advanceDeterministicImpactHash(prepared.secondaryAftermathSeed ^ 0xBB67AE8584CAA73BULL);
    prepared.preparedMorphologySeed = crater.morphologySeed;
    prepared.preparedGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;
    prepared.preparedExcavationDepthMeters = crater.excavationDepthMeters;
    prepared.preparedRimHeightMeters = crater.rimHeightMeters;
    prepared.preparedCentralUpliftHeightMeters = crater.centralUpliftHeightMeters;
    prepared.preparedBurialFillMeters = crater.burialFillMeters;
    prepared.preparedDegradationFraction = crater.degradationFraction;
    prepared.preparedComplexityBlend = crater.complexityBlend;
    prepared.hasPrecomputedAftermath = true;

    // Always construct the deterministic local tangent frame so both oblique (< 45 deg) and steep (>= 45 deg) craters
    // orient polygonal rim harmonics, radial ejecta lobes, boulders, and secondary scours identically in world space.
    computeImpactDownrangeAxes(prepared.centerDirection, static_cast<double>(crater.impactAzimuthRadians),
                               prepared.downrangeAxis, prepared.crossrangeAxis);
    if (prepared.isOblique) {
        prepared.harmonics = computeObliqueEjectaHarmonicCoefficients(impactAngleRadians);
    }
    return prepared;
}

} // namespace derivean::simulation::crustalImpacts
