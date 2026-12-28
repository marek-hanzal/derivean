#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::brittleDiscontinuity {

JointCleavageTensor evaluateJointCleavageTensor(double bedThicknessMeters, double competenceFraction,
                                                double brittleDamageFraction, double fabricCoherenceFraction,
                                                const glm::dvec3& beddingNormalUnit, const glm::dvec3& strikeUnit,
                                                double signedHorizontalConvergencePerSecond,
                                                double coolingContractionFraction) noexcept {
    glm::dvec3 orthonormalStrikeUnit{};
    glm::dvec3 crossStrikeUnit{};
    glm::dvec3 orthonormalBeddingNormal{};
    buildRightHandedTangentBasis(beddingNormalUnit, strikeUnit, orthonormalStrikeUnit, crossStrikeUnit,
                                 orthonormalBeddingNormal);

    const double clampedCompetence = std::clamp(competenceFraction, 0.0, 1.0);
    const double clampedDamage = std::clamp(brittleDamageFraction, 0.0, 1.0);
    const double clampedCoherence = std::clamp(fabricCoherenceFraction, 0.0, 1.0);
    const double clampedCooling = std::clamp(coolingContractionFraction, 0.0, 1.0);
    const double safeBedThicknessMeters = std::max(bedThicknessMeters, minimumJointSpacingMeters);

    // Ladeira & Price (1981) empirical bed-thickness law: linear spacing S = slope * H_bed for thin beds,
    // transitioning via Michaelis-Menten saturation toward maximumAsymptoticJointSpacingMeters in thick strata.
    const double thinBedSlope = thinBedJointSpacingSlopeWeak +
                                (thinBedJointSpacingSlopeCompetent - thinBedJointSpacingSlopeWeak) * clampedCompetence;
    const double linearProportionalSpacingMeters = thinBedSlope * safeBedThicknessMeters;
    const double intactBedSpacingMeters = (maximumAsymptoticJointSpacingMeters * linearProportionalSpacingMeters) /
                                          (maximumAsymptoticJointSpacingMeters + linearProportionalSpacingMeters);

    // Higher brittle damage or thermal contraction intensifies fracture frequency and narrows joint spacing.
    const double damageDensityBoost = 1.0 + 4.5 * clampedDamage + 1.5 * clampedCooling;
    const double primarySpacingMeters =
        std::max(minimumJointSpacingMeters, intactBedSpacingMeters / damageDensityBoost);
    const double secondarySpacingMultiplier = 1.35 - 0.30 * clampedCoherence;
    const double secondarySpacingMeters =
        std::max(minimumJointSpacingMeters, primarySpacingMeters * secondarySpacingMultiplier);
    const double beddingPartingSpacingMeters =
        std::max(minimumJointSpacingMeters, std::min(safeBedThicknessMeters, 0.5 * primarySpacingMeters + 0.35));

    // Compressional regime shifts orthogonal tensile joints (90 deg) toward conjugate Mohr-Coulomb sets (~60 deg).
    const double compressionRatio =
        std::max(0.0, signedHorizontalConvergencePerSecond) / referenceConvergenceRatePerSecond;
    const double conjugateBlend = evaluateSmoothRamp(0.25, 2.0, compressionRatio);
    const double intersectionAngleRadians =
        orthogonalJointIntersectionRadians +
        (conjugateShearIntersectionRadians - orthogonalJointIntersectionRadians) * conjugateBlend;

    const double cosineIntersection = std::cos(intersectionAngleRadians);
    const double sineIntersection = std::sin(intersectionAngleRadians);
    const glm::dvec3 primaryJointNormal = orthonormalStrikeUnit;
    const glm::dvec3 secondaryJointNormal = normalizeDirectionOrFallback(
        orthonormalStrikeUnit * cosineIntersection + crossStrikeUnit * sineIntersection, crossStrikeUnit);

    // Damage- and cooling-controlled hydraulic aperture for Snow (1969) parallel-plate fracture flow.
    const double apertureActivity = std::clamp(clampedDamage + 0.35 * clampedCooling, 0.0, 1.0);
    const double meanApertureMeters =
        minimumHydraulicFractureApertureMeters +
        (maximumHydraulicFractureApertureMeters - minimumHydraulicFractureApertureMeters) *
            (apertureActivity * apertureActivity) * (0.35 + 0.65 * clampedCompetence);

    const double fractureDensityPerMeter =
        (1.0 / primarySpacingMeters) + (1.0 / secondarySpacingMeters) + (0.25 / beddingPartingSpacingMeters);

    return JointCleavageTensor{
        .primaryJointNormalUnit = primaryJointNormal,
        .secondaryJointNormalUnit = secondaryJointNormal,
        .beddingPlaneNormalUnit = orthonormalBeddingNormal,
        .primaryJointSpacingMeters = primarySpacingMeters,
        .secondaryJointSpacingMeters = secondarySpacingMeters,
        .beddingPartingSpacingMeters = beddingPartingSpacingMeters,
        .meanHydraulicApertureMeters = meanApertureMeters,
        .fractureDensityPerMeter = fractureDensityPerMeter,
        .conjugateIntersectionAngleRadians = intersectionAngleRadians,
    };
}

} // namespace derivean::engine::brittleDiscontinuity
