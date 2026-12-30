#pragma once

#include "terrain-archetypes/fn/CarveDifferentialErosion3D.hpp"
#include "terrain-archetypes/fn/DepositSurficialMantle3D.hpp"
#include "terrain-archetypes/fn/EvaluateStratigraphicHorizons3D.hpp"
#include "terrain-archetypes/fn/FractureAndBlockBreakup3D.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/WarpStratigraphicSpace3D.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes::detail {

// Pure 5-pass 3D Geological VolumeStack core pipeline (zero regional-archetype awareness; GPU-port-ready for #615).
// Scalar-only mode applies provably exact envelope skips for 100% bitwise parity with ComputeOptics == true.
template <bool ComputeOptics, bool SurfaceProjectionMode>
[[nodiscard]] inline GeologicalFieldSample evaluateGeologicalVolumeStackPreparedCore(
    const core::Vector3Double& worldPositionMeters, double radialLengthMeters, const core::Vector3Double& sphereMeters,
    double baseSignedDistanceMeters, const core::Vector3Double& safeGradientUnit, double upwardNormalComponent,
    double horizontalNormalComponent, const PreparedGeologicalColumnStack& preparedColumn,
    const PreparedGeologicalRecipeConstants& constants, const ArchetypeLodContext& lodContext,
    GeologicalDomainWarpLatticeCache* latticeCache, const PreparedColumnVolumeStackInvariants* columnInvariants,
    const GeologicalDomainWarpSample* precomputedDomainWarp, bool suppressNonIceMantle,
    bool allowConstantSphereProjections = true) noexcept {
    if constexpr (!ComputeOptics && !SurfaceProjectionMode) {
        const double safeDistanceMeters = sanitizeFiniteDouble(baseSignedDistanceMeters, 0.0);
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
                sanitizeLinearAlbedoRgb(horizonSample.linearAlbedoRgb * fissureOcclusionFactor);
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
[[nodiscard]] inline GeologicalFieldSample evaluateGeologicalVolumeStackEntryCore(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext, bool suppressNonIceMantle) noexcept {
    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const core::Vector3Double sphereMeters =
        radialLengthMeters > 1.0
            ? core::scaleVector(worldPositionMeters, preparedColumn.planetRadiusMeters / radialLengthMeters)
            : core::Vector3Double{0.0, 0.0, 0.0};
    const core::Vector3Double safeGradientUnit = sanitizeUnitDirectionVector(baseGradientUnit);
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    const PreparedGeologicalRecipeConstants constants = prepareGeologicalRecipeConstants(recipe, lodContext);
    return evaluateGeologicalVolumeStackPreparedCore<ComputeOptics, SurfaceProjectionMode>(
        worldPositionMeters, radialLengthMeters, sphereMeters, baseSignedDistanceMeters, safeGradientUnit,
        upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants, lodContext, nullptr, nullptr,
        nullptr, suppressNonIceMantle);
}

template <bool ComputeOptics>
[[nodiscard]] inline GeologicalFieldSample evaluateGeologicalSurfaceProjectionPreparedCore(
    const core::Vector3Double& surfaceWorldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, const core::Vector3Double& safeSurfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, GeologicalDomainWarpLatticeCache* latticeCache,
    const PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeSurfaceNormalUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    return evaluateGeologicalVolumeStackPreparedCore<ComputeOptics, true>(
        surfaceWorldPositionMeters, precomputedRadialLengthMeters, precomputedSphereMeters, 0.0, safeSurfaceNormalUnit,
        upwardNormalComponent, horizontalNormalComponent, preparedColumn, constants, lodContext, latticeCache,
        columnInvariants, nullptr, false);
}

} // namespace derivean::engine::terrainArchetypes::detail
