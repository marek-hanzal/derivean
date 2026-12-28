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

void accumulateDiscontinuitySample(double planeDipAngleRadians, const glm::dvec3& planeNormalUnit,
                                   const DiscontinuityDisplacementSample& sample,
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
        dominantDipRadians = planeDipAngleRadians;
        dominantPlaneNormalUnit = planeNormalUnit;
    }
}

[[nodiscard]] StructuralFieldEvaluation finalizeStructuralFieldEvaluation(
    const TectonicStrainRegimeInput& queryInput, const glm::dvec3& totalShearDisplacementMeters,
    double totalVerticalShearOffsetMeters, double crushedZoneDamageAddition, double dominantDipRadians,
    const glm::dvec3& dominantNormalUnit, std::uint32_t contributingCount,
    const ContinuumFoldField* precomputedFoldField, const TileStructuralShellCache* intrusionShellCache) noexcept {
    const ContinuumFoldField foldField =
        precomputedFoldField != nullptr ? *precomputedFoldField : evaluateContinuumFoldField(queryInput);
    const CrossCuttingIntrusionBody intrusionBody =
        evaluateCrossCuttingIntrusionFieldWithCache(queryInput, intrusionShellCache);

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

template <typename PlaneVisitor>
[[nodiscard]] StructuralFieldEvaluation evaluateDiscontinuityFieldOverPlanes(
    const TectonicStrainRegimeInput& queryInput, PlaneVisitor&& visitPreparedPlanes,
    const ContinuumFoldField* precomputedFoldField, const TileStructuralShellCache* intrusionShellCache) noexcept {
    glm::dvec3 totalShearDisplacementMeters{0.0, 0.0, 0.0};
    double totalVerticalShearOffsetMeters = 0.0;
    double crushedZoneDamageAddition = 0.0;
    double dominantMagnitude = 0.0;
    double dominantDipRadians = 0.0;
    glm::dvec3 dominantNormalUnit{0.0, 0.0, 0.0};
    std::uint32_t contributingCount = 0U;

    const double safeRadiusMeters = std::max(queryInput.planetRadiusMeters, minimumPlanetRadiusMeters);
    const glm::dvec3 queryOriginUnit =
        normalizeDirectionOrFallback(queryInput.crustMaterialOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    visitPreparedPlanes([&](const PreparedShearDiscontinuityPlane& preparedPlane) noexcept {
        const DiscontinuityDisplacementSample sample = evaluatePreparedShearDiscontinuityPlaneAtPoint(
            preparedPlane, queryOriginUnit, queryInput.elevationMeters, safeRadiusMeters);
        accumulateDiscontinuitySample(preparedPlane.plane.dipAngleRadians, preparedPlane.planeNormalUnit, sample,
                                      totalShearDisplacementMeters, totalVerticalShearOffsetMeters,
                                      crushedZoneDamageAddition, dominantMagnitude, dominantDipRadians,
                                      dominantNormalUnit, contributingCount);
    });

    return finalizeStructuralFieldEvaluation(queryInput, totalShearDisplacementMeters, totalVerticalShearOffsetMeters,
                                             crushedZoneDamageAddition, dominantDipRadians, dominantNormalUnit,
                                             contributingCount, precomputedFoldField, intrusionShellCache);
}

} // namespace

StructuralFieldEvaluation evaluateBrittleDiscontinuityFieldWithPreparedPlanes(
    const TectonicStrainRegimeInput& queryInput, std::span<const PreparedShearDiscontinuityPlane> preparedPlanes,
    const ContinuumFoldField* precomputedFoldField, const TileStructuralShellCache* intrusionShellCache) noexcept {
    return evaluateDiscontinuityFieldOverPlanes(
        queryInput,
        [&](auto&& consumePlane) noexcept {
            for (const PreparedShearDiscontinuityPlane& preparedPlane : preparedPlanes) {
                consumePlane(preparedPlane);
            }
        },
        precomputedFoldField, intrusionShellCache);
}

double evaluatePreparedShearVerticalOffsetOnly(
    const glm::dvec3& queryOriginDirection, double queryElevationMeters, double planetRadiusMeters,
    std::span<const PreparedShearDiscontinuityPlane> preparedPlanes) noexcept {
    const double safeRadiusMeters = std::max(planetRadiusMeters, minimumPlanetRadiusMeters);
    const glm::dvec3 queryOriginUnit = normalizeDirectionOrFallback(queryOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    double totalVerticalShearOffsetMeters = 0.0;
    for (const PreparedShearDiscontinuityPlane& preparedPlane : preparedPlanes) {
        const DiscontinuityDisplacementSample sample = evaluatePreparedShearDiscontinuityPlaneAtPoint(
            preparedPlane, queryOriginUnit, queryElevationMeters, safeRadiusMeters);
        const double magnitudeMeters = glm::length(sample.worldDisplacementMeters);
        if ((magnitudeMeters > 1.0e-12) || (sample.crushedZoneDamageAddition > 1.0e-9)) {
            totalVerticalShearOffsetMeters += sample.verticalDisplacementMeters;
        }
    }
    return totalVerticalShearOffsetMeters;
}

StructuralFieldEvaluation evaluateBrittleDiscontinuityFieldWithPlanes(
    const TectonicStrainRegimeInput& queryInput,
    std::span<const ShearDiscontinuityPlane> explicitDiscontinuityPlanes) noexcept {
    return evaluateDiscontinuityFieldOverPlanes(
        queryInput,
        [&](auto&& consumePlane) noexcept {
            for (const ShearDiscontinuityPlane& plane : explicitDiscontinuityPlanes) {
                consumePlane(prepareShearDiscontinuityPlane(plane));
            }
        },
        nullptr, nullptr);
}

StructuralFieldEvaluation evaluateBrittleDiscontinuityFieldWithCaches(
    const TectonicStrainRegimeInput& queryInput, const TileStructuralShellCache* macroShearShellCache,
    const TileStructuralShellCache* mesoShearShellCache, const ContinuumFoldField* precomputedFoldField,
    const TileStructuralShellCache* intrusionShellCache) noexcept {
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
                                      double occupancyThreshold, const TileStructuralShellCache* tierCache) noexcept {
            const auto visitSite = [&](const StructuralShellSite& site) noexcept {
                if (extractNormalizedUnitSample(site.deterministicHashBits, 48U) > occupancyThreshold) {
                    return;
                }
                const ShearDiscontinuityPlane plane = synthesizeShellDiscontinuityPlane(site, queryInput, isMacroTier);
                const PreparedShearDiscontinuityPlane preparedPlane = prepareShearDiscontinuityPlane(plane);
                const DiscontinuityDisplacementSample sample = evaluatePreparedShearDiscontinuityPlaneAtPoint(
                    preparedPlane, queryOriginUnit, queryInput.elevationMeters, safeRadiusMeters);
                accumulateDiscontinuitySample(plane.dipAngleRadians, preparedPlane.planeNormalUnit, sample,
                                              totalShearDisplacementMeters, totalVerticalShearOffsetMeters,
                                              crushedZoneDamageAddition, dominantMagnitude, dominantDipRadians,
                                              dominantNormalUnit, contributingCount);
            };
            if (tierCache != nullptr) {
                tierCache->visitNeighborhood(queryShellPositionMeters, visitSite);
            } else {
                visitStructuralShellNeighborhood(queryShellPositionMeters, spacingMeters, safeRadiusMeters,
                                                 baseSeed ^ seedSalt, visitSite);
            }
        };

        evaluateTier(macroShearLatticeSpacingMeters, macroShearLatticeSeedSalt, true, 0.48, macroShearShellCache);
        evaluateTier(mesoShearLatticeSpacingMeters, mesoShearLatticeSeedSalt, false, 0.36, mesoShearShellCache);
    }

    return finalizeStructuralFieldEvaluation(queryInput, totalShearDisplacementMeters, totalVerticalShearOffsetMeters,
                                             crushedZoneDamageAddition, dominantDipRadians, dominantNormalUnit,
                                             contributingCount, precomputedFoldField, intrusionShellCache);
}

StructuralFieldEvaluation evaluateBrittleDiscontinuityField(const TectonicStrainRegimeInput& queryInput) noexcept {
    return evaluateBrittleDiscontinuityFieldWithCaches(queryInput, nullptr, nullptr, nullptr, nullptr);
}

} // namespace derivean::engine::brittleDiscontinuity
