// Cohesive owner (314 lines): unified 5-pass VolumeStack orchestrator with exact scalar/optics parity, 4-tap batching,
// and Band B entry points.
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"

#include "terrain-archetypes/fn/CarveDifferentialErosion3D.hpp"
#include "terrain-archetypes/fn/DepositSurficialMantle3D.hpp"
#include "terrain-archetypes/fn/EvaluateStratigraphicHorizons3D.hpp"
#include "terrain-archetypes/fn/FractureAndBlockBreakup3D.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/WarpStratigraphicSpace3D.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {
namespace {

template <bool ComputeOptics, bool SurfaceProjectionMode>
[[nodiscard]] GeologicalFieldSample evaluateGeologicalVolumeStackPreparedInternal(
    const core::Vector3Double& worldPositionMeters, double radialLengthMeters, const core::Vector3Double& sphereMeters,
    double baseSignedDistanceMeters, const core::Vector3Double& safeGradientUnit, double upwardNormalComponent,
    double horizontalNormalComponent, const PreparedGeologicalColumnStack& preparedColumn,
    const detail::PreparedGeologicalRecipeConstants& constants, const ArchetypeLodContext& lodContext,
    detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants,
    const detail::GeologicalDomainWarpSample* precomputedDomainWarp, bool suppressNonIceMantle,
    bool allowConstantSphereProjections = true) noexcept {
    // Provably exact scalar-only envelope skip: outside [-maximumCarveEnvelopeMeters, +maximumAddEnvelopeMeters]
    // (and outside the basal arch sill window when arches are active), Passes 3-5 are mathematically guaranteed to
    // add 0.0 to safeDistanceMeters, preserving 100% bitwise equality with ComputeOptics == true everywhere.
    if constexpr (!ComputeOptics && !SurfaceProjectionMode) {
        const double safeDistanceMeters = detail::sanitizeFiniteDouble(baseSignedDistanceMeters, 0.0);
        const bool outsideVerticalArchWindow = [&]() noexcept {
            if (!constants.hasBasalArch) {
                return true;
            }
            const double relativeElevationMeters =
                (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
            const double verticalAboveSillMeters = relativeElevationMeters - constants.archFloorClearanceMeters;
            return verticalAboveSillMeters < constants.minimumArchSillMeters ||
                   verticalAboveSillMeters > constants.maximumArchSillMeters;
        }();
        if (outsideVerticalArchWindow && (safeDistanceMeters > constants.maximumAddEnvelopeMeters ||
                                          safeDistanceMeters < -constants.maximumCarveEnvelopeMeters)) {
            return GeologicalFieldSample{.signedDistanceMeters = safeDistanceMeters};
        }
    }

    // Pass 1: 3D multi-scale domain warp + stratigraphic deformation (tilt, asymmetric folds, dipping fault planes).
    const StratigraphicWarpSample warpSample = warpStratigraphicSpace3DPrepared<false, false>(
        worldPositionMeters, radialLengthMeters, sphereMeters, preparedColumn, constants, latticeCache,
        columnInvariants, precomputedDomainWarp, allowConstantSphereProjections);

    // Pass 2: Authoritative stratigraphy horizons + 1 KB LUT uneven physical sub-strata.
    StratigraphicHorizonSample horizonSample =
        evaluateStratigraphicHorizons3DPrepared(warpSample, preparedColumn, constants, ComputeOptics, columnInvariants);

    // Pass 3: True 3D differential erosion carving (hard caprock overhangs & soft-bed undercuts, Nyquist-gated).
    const double erodedSignedDistanceMeters = carveDifferentialErosion3DPrepared(
        worldPositionMeters, radialLengthMeters, sphereMeters, baseSignedDistanceMeters, safeGradientUnit,
        upwardNormalComponent, horizontalNormalComponent, warpSample, horizonSample, preparedColumn, constants,
        SurfaceProjectionMode, latticeCache, columnInvariants);

    // Pass 4: Conjugate 3D brittle fracture planes & sharp block breakup.
    const double localMacroSlope =
        upwardNormalComponent > 1.0e-4 ? (horizontalNormalComponent / upwardNormalComponent) : 100.0;
    const bool talusMayUseFractureProximity =
        !suppressNonIceMantle && constants.talusBudget > 1.0e-4 &&
        (columnInvariants != nullptr ? columnInvariants->fluidExclusion > 1.0e-4 : true) &&
        localMacroSlope > constants.reposeSlopeTangent && horizontalNormalComponent > constants.sineRepose + 1.0e-4;
    const FractureBreakupSample fractureSample = fractureAndBlockBreakup3DPrepared(
        worldPositionMeters, radialLengthMeters, sphereMeters, erodedSignedDistanceMeters, warpSample, horizonSample,
        preparedColumn, constants, lodContext, SurfaceProjectionMode, columnInvariants, ComputeOptics,
        talusMayUseFractureProximity);

    if constexpr (ComputeOptics) {
        if (fractureSample.fractureProximity > 0.0f) {
            const float fissureOcclusionFactor =
                std::clamp(1.0f - 0.42f * fractureSample.fractureProximity, 0.45f, 1.0f);
            horizonSample.linearAlbedoRgb =
                detail::sanitizeLinearAlbedoRgb(horizonSample.linearAlbedoRgb * fissureOcclusionFactor);
            horizonSample.roughness =
                std::clamp(horizonSample.roughness + 0.10f * fractureSample.fractureProximity, 0.10f, 0.98f);
        }
    }

    GeologicalFieldSample fieldSample{
        .signedDistanceMeters = fractureSample.fracturedSignedDistanceMeters,
        .stratigraphicHeightMeters = warpSample.stratigraphicHeightMeters,
        .layerHardness = horizonSample.layerHardness,
        .layerBrittleness = horizonSample.layerBrittleness,
        .fractureProximity = fractureSample.fractureProximity,
        .mantleCoverWeight = 0.0f,
        .surficialDepositKind = surficialDepositKindNone,
        .dominantHorizonIndex = horizonSample.dominantHorizonIndex,
        .primaryMatterClass = horizonSample.primaryMatterClass,
        .secondaryMatterClass = horizonSample.secondaryMatterClass,
        .secondaryMatterBlend = horizonSample.secondaryMatterBlend,
        .linearAlbedoRgb = horizonSample.linearAlbedoRgb,
        .roughness = horizonSample.roughness,
        .wetness = 0.0f,
        .stratigraphicBandPhase = horizonSample.stratigraphicBandPhase,
        .temperatureKelvin = preparedColumn.surfaceTemperatureKelvin,
    };

    // Pass 5: 3D surficial mantle deposition (repose-bounded talus, 3D soil cap + turf lip, snow/glacial ice mantle).
    depositSurficialMantle3DPrepared(
        worldPositionMeters, radialLengthMeters, sphereMeters, fractureSample.fracturedSignedDistanceMeters,
        safeGradientUnit, upwardNormalComponent, horizontalNormalComponent, horizonSample,
        fractureSample.fractureProximity, preparedColumn, constants, fieldSample, ComputeOptics, SurfaceProjectionMode,
        suppressNonIceMantle, latticeCache, columnInvariants);
    return fieldSample;
}

template <bool ComputeOptics, bool SurfaceProjectionMode>
[[nodiscard]] GeologicalFieldSample evaluateGeologicalVolumeStackEntry(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext, bool suppressNonIceMantle) noexcept {
    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const core::Vector3Double sphereMeters =
        radialLengthMeters > 1.0
            ? core::scaleVector(worldPositionMeters, preparedColumn.planetRadiusMeters / radialLengthMeters)
            : core::Vector3Double{0.0, 0.0, 0.0};
    const core::Vector3Double safeGradientUnit = detail::sanitizeUnitDirectionVector(baseGradientUnit);
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    const detail::PreparedGeologicalRecipeConstants constants =
        detail::prepareGeologicalRecipeConstants(recipe, lodContext);
    return evaluateGeologicalVolumeStackPreparedInternal<ComputeOptics, SurfaceProjectionMode>(
        worldPositionMeters, radialLengthMeters, sphereMeters, baseSignedDistanceMeters, safeGradientUnit,
        upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants, lodContext, nullptr, nullptr,
        nullptr, suppressNonIceMantle);
}

} // namespace

GeologicalFieldSample evaluateGeologicalVolumeStack3D(const core::Vector3Double& worldPositionMeters,
                                                      double baseSignedDistanceMeters,
                                                      const core::Vector3Double& baseGradientUnit,
                                                      const PreparedGeologicalColumnStack& preparedColumn,
                                                      const GeologicalStackRecipe& recipe,
                                                      const ArchetypeLodContext& lodContext,
                                                      bool suppressNonIceMantleForOverhangCeiling) noexcept {
    return evaluateGeologicalVolumeStackEntry<true, false>(worldPositionMeters, baseSignedDistanceMeters,
                                                           baseGradientUnit, preparedColumn, recipe, lodContext,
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
    return evaluateGeologicalVolumeStackPreparedInternal<true, false>(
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
    return evaluateGeologicalVolumeStackEntry<false, false>(worldPositionMeters, baseSignedDistanceMeters,
                                                            baseGradientUnit, preparedColumn, recipe, lodContext, false)
        .signedDistanceMeters;
}

double evaluateGeologicalVolumeStackSignedDistancePrepared(
    const core::Vector3Double& worldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& safeGradientUnit, double upwardNormalComponent, double horizontalNormalComponent,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    return evaluateGeologicalVolumeStackPreparedInternal<false, false>(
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
            evaluateGeologicalVolumeStackPreparedInternal<false, false>(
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
    return evaluateGeologicalVolumeStackEntry<true, true>(surfaceWorldPositionMeters, 0.0, surfaceNormalUnit,
                                                          preparedColumn, recipe, lodContext, false);
}

GeologicalFieldSample evaluateGeologicalSurfaceProjectionPrepared(
    const core::Vector3Double& surfaceWorldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, const core::Vector3Double& safeSurfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeSurfaceNormalUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    return evaluateGeologicalVolumeStackPreparedInternal<true, true>(
        surfaceWorldPositionMeters, precomputedRadialLengthMeters, precomputedSphereMeters, 0.0, safeSurfaceNormalUnit,
        upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants, lodContext, latticeCache,
        columnInvariants, nullptr, false);
}

double evaluateGeologicalSurfaceProjectionSignedDistanceMeters(const core::Vector3Double& surfaceWorldPositionMeters,
                                                               const core::Vector3Double& surfaceNormalUnit,
                                                               const PreparedGeologicalColumnStack& preparedColumn,
                                                               const GeologicalStackRecipe& recipe,
                                                               const ArchetypeLodContext& lodContext) noexcept {
    return evaluateGeologicalVolumeStackEntry<false, true>(surfaceWorldPositionMeters, 0.0, surfaceNormalUnit,
                                                           preparedColumn, recipe, lodContext, false)
        .signedDistanceMeters;
}

double evaluateGeologicalSurfaceProjectionSignedDistancePrepared(
    const core::Vector3Double& surfaceWorldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, const core::Vector3Double& safeSurfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeSurfaceNormalUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    return evaluateGeologicalVolumeStackPreparedInternal<false, true>(
               surfaceWorldPositionMeters, precomputedRadialLengthMeters, precomputedSphereMeters, 0.0,
               safeSurfaceNormalUnit, upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants,
               lodContext, latticeCache, columnInvariants, nullptr, false)
        .signedDistanceMeters;
}

} // namespace derivean::engine::terrainArchetypes
