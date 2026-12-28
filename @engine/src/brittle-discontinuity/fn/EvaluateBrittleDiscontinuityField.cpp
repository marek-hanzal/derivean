#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateContinuumFoldsAndIntrusions.hpp"
#include "brittle-discontinuity/fn/EvaluateOkadaDiscontinuity.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::brittleDiscontinuity {

namespace {

void accumulateDiscontinuitySample(const ShearDiscontinuityPlane& plane, const DiscontinuityDisplacementSample& sample,
                                   glm::dvec3& accumulatedDisplacementMeters, double& accumulatedVerticalMeters,
                                   double& accumulatedCrushedDamage, double& dominantDisplacementMagnitude,
                                   double& dominantDipRadians, glm::dvec3& dominantPlaneNormalUnit,
                                   std::uint32_t& contributingCount) noexcept {
    const double magnitudeMeters = glm::length(sample.worldDisplacementMeters);
    if (!(magnitudeMeters > 1.0e-12) && !(sample.crushedZoneDamageAddition > 1.0e-9)) {
        return;
    }
    accumulatedDisplacementMeters += sample.worldDisplacementMeters;
    accumulatedVerticalMeters += sample.verticalDisplacementMeters;
    accumulatedCrushedDamage =
        1.0 - (1.0 - accumulatedCrushedDamage) * (1.0 - std::clamp(sample.crushedZoneDamageAddition, 0.0, 1.0));
    ++contributingCount;

    if (magnitudeMeters > dominantDisplacementMagnitude) {
        dominantDisplacementMagnitude = magnitudeMeters;
        dominantDipRadians = plane.dipAngleRadians;
        const double sineDip = std::sin(plane.dipAngleRadians);
        const double cosineDip = std::cos(plane.dipAngleRadians);
        dominantPlaneNormalUnit = normalizeDirectionOrFallback(plane.upDipHorizontalUnitDirection * sineDip -
                                                                   plane.radialUpUnitDirection * cosineDip,
                                                               plane.upDipHorizontalUnitDirection);
    }
}

[[nodiscard]] StructuralFieldEvaluation finalizeStructuralFieldEvaluation(
    const TectonicStrainRegimeInput& queryInput, const glm::dvec3& totalShearDisplacementMeters,
    double totalVerticalShearOffsetMeters, double crushedZoneDamageAddition, double dominantDipRadians,
    const glm::dvec3& dominantNormalUnit, std::uint32_t contributingCount) noexcept {
    const ContinuumFoldField foldField = evaluateContinuumFoldField(queryInput);
    const CrossCuttingIntrusionBody intrusionBody = evaluateCrossCuttingIntrusionField(queryInput);

    const glm::dvec3 totalMaterialDisplacementMeters =
        totalShearDisplacementMeters + foldField.horizontalShorteningShiftMeters;
    const double safeRadiusMeters = std::max(queryInput.planetRadiusMeters, minimumPlanetRadiusMeters);
    const glm::dvec3 queryOriginUnit =
        normalizeDirectionOrFallback(queryInput.crustMaterialOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 restoredPositionMeters =
        queryOriginUnit * safeRadiusMeters -
        (totalMaterialDisplacementMeters -
         queryOriginUnit * glm::dot(totalMaterialDisplacementMeters, queryOriginUnit));
    const glm::dvec3 restoredOriginDirection = normalizeDirectionOrFallback(restoredPositionMeters, queryOriginUnit);

    // Inverse Lagrangian stratigraphic coordinate: raised hanging wall exposes deeper older strata at elevation z.
    const double restoredStratigraphicElevationMeters =
        queryInput.elevationMeters - totalVerticalShearOffsetMeters - foldField.stratigraphicVerticalWarpMeters;
    const double clampedBaseDamage = std::clamp(queryInput.brittleDamageFraction, 0.0, 1.0);
    const double clampedCrushedDamage = std::clamp(crushedZoneDamageAddition, 0.0, maximumCrushedZoneDamageAddition);
    const double effectiveDamage = std::clamp(clampedBaseDamage + clampedCrushedDamage, 0.0, 1.0);

    return StructuralFieldEvaluation{
        .totalMaterialDisplacementMeters = totalMaterialDisplacementMeters,
        .restoredMaterialOriginDirection = restoredOriginDirection,
        .restoredStratigraphicElevationMeters = restoredStratigraphicElevationMeters,
        .verticalShearOffsetMeters = totalVerticalShearOffsetMeters,
        .crushedZoneDamageAddition = clampedCrushedDamage,
        .effectiveBrittleDamageFraction = effectiveDamage,
        .foldField = foldField,
        .intrusionBody = intrusionBody,
        .dominantDiscontinuityDipRadians = dominantDipRadians,
        .dominantDiscontinuityNormalUnit = dominantNormalUnit,
        .contributingDiscontinuityCount = contributingCount,
    };
}

} // namespace

StructuralFieldEvaluation evaluateBrittleDiscontinuityFieldWithPlanes(
    const TectonicStrainRegimeInput& queryInput,
    std::span<const ShearDiscontinuityPlane> explicitDiscontinuityPlanes) noexcept {
    glm::dvec3 totalShearDisplacementMeters{0.0, 0.0, 0.0};
    double totalVerticalShearOffsetMeters = 0.0;
    double crushedZoneDamageAddition = 0.0;
    double dominantMagnitude = 0.0;
    double dominantDipRadians = 0.0;
    glm::dvec3 dominantNormalUnit{0.0, 0.0, 0.0};
    std::uint32_t contributingCount = 0U;

    for (const ShearDiscontinuityPlane& plane : explicitDiscontinuityPlanes) {
        const DiscontinuityDisplacementSample sample = evaluateShearDiscontinuityPlaneAtPoint(
            plane, queryInput.crustMaterialOriginDirection, queryInput.elevationMeters, queryInput.planetRadiusMeters);
        accumulateDiscontinuitySample(plane, sample, totalShearDisplacementMeters, totalVerticalShearOffsetMeters,
                                      crushedZoneDamageAddition, dominantMagnitude, dominantDipRadians,
                                      dominantNormalUnit, contributingCount);
    }

    return finalizeStructuralFieldEvaluation(queryInput, totalShearDisplacementMeters, totalVerticalShearOffsetMeters,
                                             crushedZoneDamageAddition, dominantDipRadians, dominantNormalUnit,
                                             contributingCount);
}

StructuralFieldEvaluation evaluateBrittleDiscontinuityField(const TectonicStrainRegimeInput& queryInput) noexcept {
    glm::dvec3 totalShearDisplacementMeters{0.0, 0.0, 0.0};
    double totalVerticalShearOffsetMeters = 0.0;
    double crushedZoneDamageAddition = 0.0;
    double dominantMagnitude = 0.0;
    double dominantDipRadians = 0.0;
    glm::dvec3 dominantNormalUnit{0.0, 0.0, 0.0};
    std::uint32_t contributingCount = 0U;

    const double strainMagnitude =
        std::hypot(queryInput.signedHorizontalConvergencePerSecond / referenceConvergenceRatePerSecond,
                   std::max(0.0, queryInput.shearStrainRatePerSecond) / referenceShearStrainRatePerSecond);
    if (queryInput.brittleDamageFraction > 0.08 && strainMagnitude > 0.05) {
        const double safeRadiusMeters = std::max(queryInput.planetRadiusMeters, minimumPlanetRadiusMeters);
        const glm::dvec3 queryOriginUnit =
            normalizeDirectionOrFallback(queryInput.crustMaterialOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
        const glm::dvec3 queryShellPositionMeters = queryOriginUnit * safeRadiusMeters;
        const std::uint64_t baseSeed = queryInput.worldSeed != 0U ? queryInput.worldSeed : defaultStructuralSeed;

        const auto evaluateTier = [&](double spacingMeters, std::uint64_t seedSalt, bool isMacroTier,
                                      double occupancyThreshold) noexcept {
            visitStructuralShellNeighborhood(
                queryShellPositionMeters, spacingMeters, safeRadiusMeters, baseSeed ^ seedSalt,
                [&](const StructuralShellSite& site) noexcept {
                    if (extractNormalizedUnitSample(site.deterministicHashBits, 48U) > occupancyThreshold) {
                        return;
                    }
                    const ShearDiscontinuityPlane plane =
                        synthesizeShellDiscontinuityPlane(site, queryInput, isMacroTier);
                    const DiscontinuityDisplacementSample sample = evaluateShearDiscontinuityPlaneAtPoint(
                        plane, queryOriginUnit, queryInput.elevationMeters, safeRadiusMeters);
                    accumulateDiscontinuitySample(plane, sample, totalShearDisplacementMeters,
                                                  totalVerticalShearOffsetMeters, crushedZoneDamageAddition,
                                                  dominantMagnitude, dominantDipRadians, dominantNormalUnit,
                                                  contributingCount);
                });
        };

        evaluateTier(macroShearLatticeSpacingMeters, macroShearLatticeSeedSalt, true, 0.48);
        evaluateTier(mesoShearLatticeSpacingMeters, mesoShearLatticeSeedSalt, false, 0.36);
    }

    return finalizeStructuralFieldEvaluation(queryInput, totalShearDisplacementMeters, totalVerticalShearOffsetMeters,
                                             crushedZoneDamageAddition, dominantDipRadians, dominantNormalUnit,
                                             contributingCount);
}

} // namespace derivean::engine::brittleDiscontinuity
