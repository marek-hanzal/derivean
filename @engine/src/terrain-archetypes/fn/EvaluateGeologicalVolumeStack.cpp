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

    // Pass 5: 3D surficial mantle deposition (repose-bounded talus, 3D soil cap + turf lip, leeward/ledge snow).
    depositSurficialMantle3D(worldPositionMeters, fractureSample.fracturedSignedDistanceMeters, baseGradientUnit,
                             horizonSample, fractureSample.fractureProximity, preparedColumn, recipe, lodContext,
                             fieldSample, ComputeOptics);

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

} // namespace derivean::engine::terrainArchetypes
