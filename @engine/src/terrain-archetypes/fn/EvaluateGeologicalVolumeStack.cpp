#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"

#include "terrain-archetypes/fn/CarveDifferentialErosion3D.hpp"
#include "terrain-archetypes/fn/DepositSurficialMantle3D.hpp"
#include "terrain-archetypes/fn/EvaluateStratigraphicHorizons3D.hpp"
#include "terrain-archetypes/fn/FractureAndBlockBreakup3D.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/WarpStratigraphicSpace3D.hpp"

#include <algorithm>

namespace derivean::engine::terrainArchetypes {
namespace {

template <bool ComputeOptics, bool SurfaceProjectionMode>
[[nodiscard]] GeologicalFieldSample evaluateGeologicalVolumeStackInternal(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext) noexcept {
    // Fast scalar-only envelope skip: outside the combined carving, fracture, arch, and mantle bounds, Pass 3-5
    // leave signedDistanceMeters identically unchanged (exact across all zero crossings and AO stencil probes).
    if constexpr (!ComputeOptics && !SurfaceProjectionMode) {
        const double safeDistanceMeters = detail::sanitizeFiniteDouble(baseSignedDistanceMeters, 0.0);
        const double archHeightMeters = detail::sanitizeNonNegativeDouble(recipe.basalArchApertureHeightMeters);
        const double maximumAddMeters =
            1.25 * detail::sanitizeNonNegativeDouble(recipe.hardLedgeProtrusionMeters) +
            1.10 * detail::sanitizeNonNegativeDouble(recipe.carbonateRimstoneLipOverhangMeters) +
            1.35 * detail::sanitizeNonNegativeDouble(recipe.talusDepositThicknessMeters) +
            detail::sanitizeNonNegativeDouble(recipe.soilMantleCapThicknessMeters) +
            detail::sanitizeNonNegativeDouble(recipe.soilMantleLipOverhangMeters) +
            detail::sanitizeNonNegativeDouble(recipe.snowAccumulationThicknessMeters) +
            detail::sanitizeNonNegativeDouble(recipe.cryosphereIceMantleThicknessMeters) + 0.60;
        const double maximumCarveMeters =
            1.75 * detail::sanitizeNonNegativeDouble(recipe.softLayerRecessDepthMeters) +
            1.10 * detail::sanitizeNonNegativeDouble(recipe.carbonateRimstoneLipOverhangMeters) +
            5.2 * detail::sanitizeNonNegativeDouble(recipe.fractureApertureMeters) +
            2.5 * detail::sanitizeNonNegativeDouble(recipe.cryosphereCrevasseApertureMeters) + 0.60;
        if (safeDistanceMeters > maximumAddMeters) {
            return GeologicalFieldSample{.signedDistanceMeters = safeDistanceMeters};
        }
        if (safeDistanceMeters < -maximumCarveMeters) {
            if (!(archHeightMeters > 0.5)) {
                return GeologicalFieldSample{.signedDistanceMeters = safeDistanceMeters};
            }
            const double radialLengthMeters =
                core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
            const double relativeElevationMeters =
                (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
            const double verticalAboveSillMeters =
                relativeElevationMeters - detail::sanitizeNonNegativeDouble(recipe.basalArchFloorClearanceMeters);
            if (verticalAboveSillMeters < -3.5 || verticalAboveSillMeters > archHeightMeters + 4.5) {
                return GeologicalFieldSample{.signedDistanceMeters = safeDistanceMeters};
            }
        }
    }

    // Pass 1: 3D multi-scale domain warp + stratigraphic deformation (tilt, asymmetric folds, dipping fault planes).
    const StratigraphicWarpSample warpSample =
        warpStratigraphicSpace3D(worldPositionMeters, preparedColumn, recipe, lodContext);

    // Pass 2: Authoritative stratigraphy horizons + deterministic uneven physical sub-strata.
    StratigraphicHorizonSample horizonSample =
        evaluateStratigraphicHorizons3D(warpSample, preparedColumn, recipe, ComputeOptics);

    // Pass 3: True 3D differential erosion carving (hard caprock overhangs & soft-bed undercuts, Nyquist-gated).
    const double erodedSignedDistanceMeters =
        carveDifferentialErosion3D(worldPositionMeters, baseSignedDistanceMeters, baseGradientUnit, warpSample,
                                   horizonSample, preparedColumn, recipe, lodContext, SurfaceProjectionMode);

    // Pass 4: Conjugate 3D brittle fracture planes & sharp block breakup.
    const FractureBreakupSample fractureSample =
        fractureAndBlockBreakup3D(worldPositionMeters, erodedSignedDistanceMeters, warpSample, horizonSample,
                                  preparedColumn, recipe, lodContext, SurfaceProjectionMode);

    // Micro-shadowed rock fissure darkening on fractured bedrock prior to surficial mantle burial.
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
        .temperatureKelvin = static_cast<float>(preparedColumn.surfaceTemperatureKelvin),
    };

    // Pass 5: 3D surficial mantle deposition (repose-bounded talus, 3D soil cap + turf lip, snow/glacial ice mantle).
    depositSurficialMantle3D(worldPositionMeters, fractureSample.fracturedSignedDistanceMeters, baseGradientUnit,
                             horizonSample, fractureSample.fractureProximity, preparedColumn, recipe, lodContext,
                             fieldSample, ComputeOptics, SurfaceProjectionMode);

    return fieldSample;
}

} // namespace

GeologicalFieldSample evaluateGeologicalVolumeStack3D(const core::Vector3Double& worldPositionMeters,
                                                      double baseSignedDistanceMeters,
                                                      const core::Vector3Double& baseGradientUnit,
                                                      const PreparedGeologicalColumnStack& preparedColumn,
                                                      const GeologicalStackRecipe& recipe,
                                                      const ArchetypeLodContext& lodContext) noexcept {
    return evaluateGeologicalVolumeStackInternal<true, false>(worldPositionMeters, baseSignedDistanceMeters,
                                                              baseGradientUnit, preparedColumn, recipe, lodContext);
}

double evaluateGeologicalVolumeStackSignedDistanceMeters(const core::Vector3Double& worldPositionMeters,
                                                         double baseSignedDistanceMeters,
                                                         const core::Vector3Double& baseGradientUnit,
                                                         const PreparedGeologicalColumnStack& preparedColumn,
                                                         const GeologicalStackRecipe& recipe,
                                                         const ArchetypeLodContext& lodContext) noexcept {
    return evaluateGeologicalVolumeStackInternal<false, false>(worldPositionMeters, baseSignedDistanceMeters,
                                                               baseGradientUnit, preparedColumn, recipe, lodContext)
        .signedDistanceMeters;
}

GeologicalFieldSample evaluateGeologicalSurfaceProjection(const core::Vector3Double& surfaceWorldPositionMeters,
                                                          const core::Vector3Double& surfaceNormalUnit,
                                                          const PreparedGeologicalColumnStack& preparedColumn,
                                                          const GeologicalStackRecipe& recipe,
                                                          const ArchetypeLodContext& lodContext) noexcept {
    return evaluateGeologicalVolumeStackInternal<true, true>(surfaceWorldPositionMeters, 0.0, surfaceNormalUnit,
                                                             preparedColumn, recipe, lodContext);
}

double evaluateGeologicalSurfaceProjectionSignedDistanceMeters(const core::Vector3Double& surfaceWorldPositionMeters,
                                                               const core::Vector3Double& surfaceNormalUnit,
                                                               const PreparedGeologicalColumnStack& preparedColumn,
                                                               const GeologicalStackRecipe& recipe,
                                                               const ArchetypeLodContext& lodContext) noexcept {
    return evaluateGeologicalVolumeStackInternal<false, true>(surfaceWorldPositionMeters, 0.0, surfaceNormalUnit,
                                                              preparedColumn, recipe, lodContext)
        .signedDistanceMeters;
}

} // namespace derivean::engine::terrainArchetypes
