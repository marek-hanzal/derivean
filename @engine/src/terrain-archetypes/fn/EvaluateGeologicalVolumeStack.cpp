#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalVolumeStackCore.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {

GeologicalFieldSample evaluateGeologicalVolumeStack3D(const core::Vector3Double& worldPositionMeters,
                                                      double baseSignedDistanceMeters,
                                                      const core::Vector3Double& baseGradientUnit,
                                                      const PreparedGeologicalColumnStack& preparedColumn,
                                                      const GeologicalStackRecipe& recipe,
                                                      const ArchetypeLodContext& lodContext,
                                                      bool suppressNonIceMantleForOverhangCeiling) noexcept {
    return detail::evaluateGeologicalVolumeStackEntryCore<true, false>(
        worldPositionMeters, baseSignedDistanceMeters, baseGradientUnit, preparedColumn, recipe, lodContext,
        suppressNonIceMantleForOverhangCeiling);
}

GeologicalFieldSample evaluateGeologicalVolumeStack3DPrepared(
    const core::Vector3Double& worldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& safeGradientUnit, double upwardNormalComponent, double horizontalNormalComponent,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants,
    bool suppressNonIceMantleForOverhangCeiling) noexcept {
    return detail::evaluateGeologicalVolumeStackPreparedCore<true, false>(
        worldPositionMeters, precomputedRadialLengthMeters, precomputedSphereMeters, baseSignedDistanceMeters,
        safeGradientUnit, upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants, lodContext,
        latticeCache, columnInvariants, nullptr, suppressNonIceMantleForOverhangCeiling, false);
}

double evaluateGeologicalVolumeStackSignedDistanceMeters(const core::Vector3Double& worldPositionMeters,
                                                         double baseSignedDistanceMeters,
                                                         const core::Vector3Double& baseGradientUnit,
                                                         const PreparedGeologicalColumnStack& preparedColumn,
                                                         const GeologicalStackRecipe& recipe,
                                                         const ArchetypeLodContext& lodContext) noexcept {
    return detail::evaluateGeologicalVolumeStackEntryCore<false, false>(worldPositionMeters, baseSignedDistanceMeters,
                                                                        baseGradientUnit, preparedColumn, recipe,
                                                                        lodContext, false)
        .signedDistanceMeters;
}

double evaluateGeologicalVolumeStackSignedDistancePrepared(
    const core::Vector3Double& worldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& safeGradientUnit, double upwardNormalComponent, double horizontalNormalComponent,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    return detail::evaluateGeologicalVolumeStackPreparedCore<false, false>(
               worldPositionMeters, precomputedRadialLengthMeters, precomputedSphereMeters, baseSignedDistanceMeters,
               safeGradientUnit, upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants,
               lodContext, latticeCache, columnInvariants, nullptr, false)
        .signedDistanceMeters;
}

void evaluateGeologicalVolumeStackSignedDistanceBatch4Prepared(
    const std::array<core::Vector3Double, 4U>& worldPositionsMeters,
    const std::array<double, 4U>& baseSignedDistancesMeters, const core::Vector3Double& safeGradientUnit,
    double upwardNormalComponent, double horizontalNormalComponent, const PreparedGeologicalColumnStack& preparedColumn,
    const detail::PreparedGeologicalRecipeConstants& constants, const ArchetypeLodContext& lodContext,
    detail::GeologicalDomainWarpLatticeCache* latticeCache, std::array<double, 4U>& signedDistancesOut,
    const detail::PreparedColumnVolumeStackInvariants* precomputedInvariants) noexcept {
    detail::PreparedColumnVolumeStackInvariants localInvariants{};
    const detail::PreparedColumnVolumeStackInvariants* activeInvariants = precomputedInvariants;
    if (activeInvariants == nullptr) {
        localInvariants = detail::prepareColumnVolumeStackInvariants(preparedColumn, constants);
        activeInvariants = &localInvariants;
    }
    const core::Vector3Double centerPosition =
        core::scaleVector(core::addVectors(core::addVectors(worldPositionsMeters[0U], worldPositionsMeters[1U]),
                                           core::addVectors(worldPositionsMeters[2U], worldPositionsMeters[3U])),
                          0.25);
    const double centerRadialMeters =
        core::finitePosition(centerPosition) ? core::computeVectorLength(centerPosition) : 0.0;
    const core::Vector3Double firstTapDelta = core::subtractVectors(worldPositionsMeters[0U], centerPosition);
    const double firstTapRadiusSquared = core::computeDotProduct(firstTapDelta, firstTapDelta);
    detail::GeologicalDomainWarpSample sharedCenterDomainWarp{};
    const detail::GeologicalDomainWarpSample* sharedWarpPointer = nullptr;
    if (constants.hasAnyDomainWarp && firstTapRadiusSquared <= 0.36) {
        sharedCenterDomainWarp = detail::evaluateGeologicalDomainWarp3DPrepared(
            centerPosition, preparedColumn, constants, latticeCache, activeInvariants);
        sharedWarpPointer = &sharedCenterDomainWarp;
    }
    for (std::size_t laneIndex = 0U; laneIndex < 4U; ++laneIndex) {
        const core::Vector3Double& tapPosition = worldPositionsMeters[laneIndex];
        const core::Vector3Double delta = core::subtractVectors(tapPosition, centerPosition);
        const double tapRadialMeters =
            centerRadialMeters > 1.0
                ? (centerRadialMeters + core::computeDotProduct(delta, preparedColumn.radialUpUnit))
                : 0.0;
        const core::Vector3Double tapSphereMeters =
            tapRadialMeters > 1.0 ? core::scaleVector(tapPosition, preparedColumn.planetRadiusMeters / tapRadialMeters)
                                  : core::Vector3Double{0.0, 0.0, 0.0};
        signedDistancesOut[laneIndex] =
            detail::evaluateGeologicalVolumeStackPreparedCore<false, false>(
                tapPosition, tapRadialMeters, tapSphereMeters, baseSignedDistancesMeters[laneIndex], safeGradientUnit,
                upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants, lodContext, latticeCache,
                activeInvariants, sharedWarpPointer, false, false)
                .signedDistanceMeters;
    }
}

void evaluateGeologicalVolumeStackSignedDistanceBatch4(const std::array<core::Vector3Double, 4U>& worldPositionsMeters,
                                                       const std::array<double, 4U>& baseSignedDistancesMeters,
                                                       const core::Vector3Double& baseGradientUnit,
                                                       const PreparedGeologicalColumnStack& preparedColumn,
                                                       const GeologicalStackRecipe& recipe,
                                                       const ArchetypeLodContext& lodContext,
                                                       std::array<double, 4U>& signedDistancesOut) noexcept {
    const core::Vector3Double safeGradientUnit = detail::sanitizeUnitDirectionVector(baseGradientUnit);
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    const detail::PreparedGeologicalRecipeConstants constants =
        detail::prepareGeologicalRecipeConstants(recipe, lodContext);
    detail::GeologicalDomainWarpLatticeCache sharedLatticeCache{};
    evaluateGeologicalVolumeStackSignedDistanceBatch4Prepared(
        worldPositionsMeters, baseSignedDistancesMeters, safeGradientUnit, upwardNormalComponent,
        horizontalNormalComponent, preparedColumn, constants, lodContext, &sharedLatticeCache, signedDistancesOut);
}

GeologicalFieldSample evaluateGeologicalSurfaceProjection(const core::Vector3Double& surfaceWorldPositionMeters,
                                                          const core::Vector3Double& surfaceNormalUnit,
                                                          const PreparedGeologicalColumnStack& preparedColumn,
                                                          const GeologicalStackRecipe& recipe,
                                                          const ArchetypeLodContext& lodContext) noexcept {
    return detail::evaluateGeologicalVolumeStackEntryCore<true, true>(
        surfaceWorldPositionMeters, 0.0, surfaceNormalUnit, preparedColumn, recipe, lodContext, false);
}

GeologicalFieldSample evaluateGeologicalSurfaceProjectionPrepared(
    const core::Vector3Double& surfaceWorldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, const core::Vector3Double& safeSurfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    return detail::evaluateGeologicalSurfaceProjectionPreparedCore<true>(
        surfaceWorldPositionMeters, precomputedRadialLengthMeters, precomputedSphereMeters, safeSurfaceNormalUnit,
        preparedColumn, constants, lodContext, latticeCache, columnInvariants);
}

double evaluateGeologicalSurfaceProjectionSignedDistanceMeters(const core::Vector3Double& surfaceWorldPositionMeters,
                                                               const core::Vector3Double& surfaceNormalUnit,
                                                               const PreparedGeologicalColumnStack& preparedColumn,
                                                               const GeologicalStackRecipe& recipe,
                                                               const ArchetypeLodContext& lodContext) noexcept {
    return detail::evaluateGeologicalVolumeStackEntryCore<false, true>(
               surfaceWorldPositionMeters, 0.0, surfaceNormalUnit, preparedColumn, recipe, lodContext, false)
        .signedDistanceMeters;
}

double evaluateGeologicalSurfaceProjectionSignedDistancePrepared(
    const core::Vector3Double& surfaceWorldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, const core::Vector3Double& safeSurfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    return detail::evaluateGeologicalSurfaceProjectionPreparedCore<false>(
               surfaceWorldPositionMeters, precomputedRadialLengthMeters, precomputedSphereMeters,
               safeSurfaceNormalUnit, preparedColumn, constants, lodContext, latticeCache, columnInvariants)
        .signedDistanceMeters;
}

} // namespace derivean::engine::terrainArchetypes
