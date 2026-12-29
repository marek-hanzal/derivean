#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/InternalCdlodElevationHelpers.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::terrainTileManager::detail {

// Probes a 5x5 footprint covering [-0.125, 1.125] of a near-field tile to detect active 3D Dual Contouring overhangs
// and actual water/molten/terrestrial channel fluid presence using single-tap elevation and cached SCVT triangles.
[[nodiscard]] inline bool tileRequiresNearFieldDualContouring(
    const TerrainTileBoundsKey& boundsKey, const engine::terrainArchetypes::ArchetypeLodContext& lodContext,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, bool& sawAnyWaterProbeOut) noexcept {
    using namespace engine::terrainArchetypes;
    sawAnyWaterProbeOut = false;
    if (lodContext.lodLevel > cdlodMaximumVolumetricHybridLodLevel ||
        boundsKey.edgeMeters > cdlodMaximumVolumetricHybridEdgeMeters) {
        return false;
    }

    const double minimumEast = static_cast<double>(boundsKey.westMeters);
    const double minimumSouth = static_cast<double>(boundsKey.northMeters);
    const double edgeDouble = static_cast<double>(boundsKey.edgeMeters);
    const auto liveOverlap = engine::surfaceVolumetricTerrain::detail::detectVolumetricLiveOverlayFootprintOverlap(
        &relief, explorer, planetRadiusMeters, {minimumEast, minimumSouth},
        {minimumEast + edgeDouble, minimumSouth + edgeDouble}, false);
    if (liveOverlap.touchesLiveBolideCraters || liveOverlap.touchesLiveSeismicEdits ||
        liveOverlap.touchesStratifiedContinuum) {
        sawAnyWaterProbeOut = true;
        return true;
    }

    constexpr ArchetypeDebugSettings probeDebugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    const LiveArchetypeEvents liveEvents{};
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    thread_local DirectColumnTriangleCache triangleCache{};
    ++triangleCache.generation;
    thread_local PreparedBolideTileCraterList probeBolideCraters{};
    probeBolideCraters.valid = false;
    bool preparedBolideAttempted = false;

    const bool lodPermitsThreeDimensional = lodContext.lodLevel <= archetypeThreeDimensionalMaximumLodLevel;
    const double probeFilterWidthMeters =
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    bool requiresThreeDimensional = false;
    constexpr std::array<double, 5U> fractions{{-0.125, 0.1875, 0.5, 0.8125, 1.125}};

    for (const double southFraction : fractions) {
        const double southMeters = minimumSouth + southFraction * edgeDouble;
        for (const double eastFraction : fractions) {
            const double eastMeters = minimumEast + eastFraction * edgeDouble;
            const core::Vector3Double unitDirection =
                sampleCdlodChartUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
            const WorldArchetypeContext worldContext = sampleWorldArchetypeContextDirect(
                relief, unitDirection, planetRadiusMeters, triangleHint, liveEvents, &triangleCache);
            if (worldContext.hasWater) {
                sawAnyWaterProbeOut = true;
            }
            if (requiresThreeDimensional && sawAnyWaterProbeOut) {
                return true;
            }

            const RegionalArchetypeWeights regionalWeights =
                evaluateRegionalArchetype(worldContext, probeDebugSettings, false);
            if (regionalWeights.isFallback) {
                continue;
            }

            if (!sawAnyWaterProbeOut) {
                const float moltenWeight =
                    regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
                if (moltenWeight > 0.0f &&
                    (worldContext.surfaceLiquidFraction > moltenSilicateMinimumLiquidFraction ||
                     worldContext.surfaceTemperatureKelvin >= silicateSolidusTemperatureKelvin)) {
                    sawAnyWaterProbeOut = true;
                }
            }

            const bool mayCarryTerrestrialFluid = !sawAnyWaterProbeOut && !worldContext.hasWater &&
                                                  regionalWeightsMayCarryTerrestrialChannelFluid(regionalWeights);
            const bool needElevationCheck = lodPermitsThreeDimensional && !requiresThreeDimensional;
            if (!needElevationCheck && !mayCarryTerrestrialFluid) {
                continue;
            }

            if (!preparedBolideAttempted &&
                regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::BolideImpactField)] > 0.0f) {
                preparedBolideAttempted = true;
                prepareCdlodTileBolideCraterList(explorer, planetRadiusMeters, minimumEast, minimumSouth, edgeDouble,
                                                 0.125 * edgeDouble, probeFilterWidthMeters, worldContext.planetSeed,
                                                 probeBolideCraters);
            }

            ArchetypeCachedPointSample cachedPoint{};
            if (needElevationCheck) {
                const ArchetypeLandCornerElevationSample elevationSample = evaluateArchetypeLandCornerElevationSample(
                    unitDirection, worldContext, regionalWeights, 1.0, probeFilterWidthMeters,
                    mayCarryTerrestrialFluid ? &cachedPoint : nullptr,
                    probeBolideCraters.valid ? &probeBolideCraters : nullptr);
                if (elevationSample.valid && elevationSample.threeDimensionalDetailAmplitudeMeters >
                                                 cdlodVolumetricOverhangAmplitudeThresholdMeters) {
                    requiresThreeDimensional = true;
                }
            }

            if (mayCarryTerrestrialFluid) {
                const ArchetypeFluidSample fluidSample = evaluateTerrestrialArchetypeFluidFromCachedPoint(
                    worldContext.worldPositionMeters, worldContext, regionalWeights,
                    archetypeFluid::archetypeFluidCanonicalFilterWidthMeters, boundsKey.edgeMeters,
                    cachedPoint.valid ? &cachedPoint : nullptr);
                if (fluidSample.hasFluid || fluidSample.fluidDepthMeters > 0.0) {
                    sawAnyWaterProbeOut = true;
                }
            }

            if (requiresThreeDimensional && sawAnyWaterProbeOut) {
                return true;
            }
        }
    }
    return requiresThreeDimensional;
}

} // namespace derivean::render::terrainTileManager::detail
