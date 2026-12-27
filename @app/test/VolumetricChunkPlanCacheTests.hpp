#pragma once

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InvalidateVolumetricChunkPlanCache.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {

// Verifies that chunkPlanCache re-evaluates a coastal chunk planned during sea-ice drawdown when relief.localFlow is
// either refilled or cleared — even when the chunk's brick was never cached in brickCache_ — while preserving an
// unaffected distant ocean chunk 400 m away outside the shallow-water patch (no global 1,536 m wipe).
[[nodiscard]] inline bool verifyVolumetricChunkPlanCacheDrawdownReboundAndIsolation() {
    using namespace engine::surfaceExplorer;
    using namespace engine::surfaceVolumetricTerrain;
    using namespace render::world;

    constexpr double radiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer(glm::dvec3{0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, radiusMeters));

    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 91U;
    planetary->referenceRadiusMeters = radiusMeters;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = 1U;
    planetary->sourceCrustalSurfaceRevision = 1U;
    planetary->hasAuthoritativeSurfaceWater = true;
    planetary->hasAuthoritativeSeaIce = true;
    planetary->cellElevationsMeters.assign(cellCount, -1.5);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-1.5));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 252.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.28f, 0.25f, 0.21f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 1.5f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.99f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 1.2f);
    planetary->processFields.valid = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.0f);
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    const auto makeWaterPatch = [&](double elevationMeters, float mobileDepthMeters, std::uint64_t patchRevision) {
        auto snapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
        snapshot->fluidKind = SurfaceFlowFluidKind::Water;
        snapshot->centerDirectionUnit = explorer.up;
        snapshot->eastAxisUnit = explorer.east;
        snapshot->southAxisUnit = explorer.south;
        snapshot->planetRadiusMeters = radiusMeters;
        snapshot->halfExtentMeters = 24.0;
        snapshot->cellSpacingMeters = 2.0;
        snapshot->edgeBlendMarginMeters = 2.0;
        snapshot->minimumNormalDot = std::cos(48.0 / radiusMeters);
        snapshot->gridSideCells = 24U;
        snapshot->patchRevision = patchRevision;
        snapshot->hasActiveMobileFlow = true;
        snapshot->carriesObstacleAwareWaves = true;
        constexpr std::size_t snapshotCells = 24U * 24U;
        snapshot->surfaceElevationMeters.assign(snapshotCells, elevationMeters);
        snapshot->temperatureKelvin.assign(snapshotCells, 252.0f);
        snapshot->liquidMassFraction.assign(snapshotCells, 1.0f);
        snapshot->mobileDepthMeters.assign(snapshotCells, mobileDepthMeters);
        snapshot->matteAlbedoRgb.assign(snapshotCells, glm::vec3{0.02f, 0.05f, 0.09f});
        snapshot->initialWaterMask.assign(snapshotCells, 1U);
        snapshot->waveExposureFraction.assign(snapshotCells, 0.0f);
        snapshot->breakingFoamFraction.assign(snapshotCells, 0.0f);
        return snapshot;
    };

    const SurfaceChunkBoundsKey coastalChunkKey{.westMeters = 0, .northMeters = 0, .edgeMeters = 4};
    const SurfaceChunkBoundsKey distantOceanChunkKey{.westMeters = 400, .northMeters = 0, .edgeMeters = 16};
    const std::array<glm::vec4, 2U> candidateChunks{{
        {static_cast<float>(coastalChunkKey.westMeters), static_cast<float>(coastalChunkKey.northMeters),
         static_cast<float>(coastalChunkKey.edgeMeters), 0.0f},
        {static_cast<float>(distantOceanChunkKey.westMeters), static_cast<float>(distantOceanChunkKey.northMeters),
         static_cast<float>(distantOceanChunkKey.edgeMeters), 0.0f},
    }};

    const auto drawdownFlow = makeWaterPatch(-2.0, 0.0f, 1U);
    const auto refilledFlow = makeWaterPatch(0.0, 1.5f, 2U);
    SurfaceRelief relief{.planetaryCells = planetary, .localFlow = drawdownFlow, .baseRevision = 1U, .revision = 1U};

    VolumetricChunkPlanCacheMap chunkPlanCache{};
    std::vector<PlannedVolumetricStaticChunk> plannedChunks;
    std::vector<VolumetricTerrainBrickKey> requestedBricks;
    planVisibleVolumetricTerrainBricks(candidateChunks, {}, explorer, relief, radiusMeters, {0.0, 0.0}, chunkPlanCache,
                                       plannedChunks, requestedBricks);
    const auto coastalDrawdownIterator = chunkPlanCache.find(coastalChunkKey);
    const auto distantInitialIterator = chunkPlanCache.find(distantOceanChunkKey);
    const bool drawdownCachedCorrectly =
        coastalDrawdownIterator != chunkPlanCache.end() && !coastalDrawdownIterator->second.hasWater &&
        !coastalDrawdownIterator->second.hasConsolidatedSeaIce &&
        coastalDrawdownIterator->second.hasPlanetaryConsolidatedSeaIce &&
        (coastalDrawdownIterator->second.liveOverlayMask &
         engine::surfaceVolumetricTerrain::detail::liveOverlayBitWaterDrawdown) != 0U &&
        distantInitialIterator != chunkPlanCache.end() && distantInitialIterator->second.hasWater &&
        distantInitialIterator->second.liveOverlayMask == 0U;

    // Transition 1: refill relief.localFlow without any brick evicted from brickCache_.
    const VolumetricTerrainCacheRevision drawdownRevision = buildVolumetricTerrainCacheRevision(relief, 1U);
    relief.localFlow = refilledFlow;
    relief.revision = 2U;
    const VolumetricTerrainCacheRevision refilledRevision = buildVolumetricTerrainCacheRevision(relief, 1U);
    invalidateVolumetricChunkPlanCacheForOverlayRevisionChange(chunkPlanCache, drawdownRevision, refilledRevision, {},
                                                               explorer, relief, radiusMeters);
    const bool refillInvalidatedOnlyCoastal =
        !chunkPlanCache.contains(coastalChunkKey) && chunkPlanCache.contains(distantOceanChunkKey);
    planVisibleVolumetricTerrainBricks(candidateChunks, {}, explorer, relief, radiusMeters, {0.0, 0.0}, chunkPlanCache,
                                       plannedChunks, requestedBricks);
    const bool refilledReevaluatedSeaIce =
        chunkPlanCache.contains(coastalChunkKey) && chunkPlanCache.at(coastalChunkKey).hasConsolidatedSeaIce;

    // Transition 2: re-enter drawdown, then clear relief.localFlow completely without any brick cached in brickCache_.
    relief.localFlow = drawdownFlow;
    relief.revision = 3U;
    invalidateVolumetricChunkPlanCacheForOverlayRevisionChange(chunkPlanCache, refilledRevision, drawdownRevision, {},
                                                               explorer, relief, radiusMeters);
    planVisibleVolumetricTerrainBricks(candidateChunks, {}, explorer, relief, radiusMeters, {0.0, 0.0}, chunkPlanCache,
                                       plannedChunks, requestedBricks);
    const bool reenteredDrawdown =
        chunkPlanCache.contains(coastalChunkKey) && !chunkPlanCache.at(coastalChunkKey).hasConsolidatedSeaIce;
    relief.localFlow.reset();
    relief.revision = 4U;
    const VolumetricTerrainCacheRevision clearedRevision = buildVolumetricTerrainCacheRevision(relief, 1U);
    invalidateVolumetricChunkPlanCacheForOverlayRevisionChange(chunkPlanCache, drawdownRevision, clearedRevision, {},
                                                               explorer, relief, radiusMeters);
    const bool clearInvalidatedOnlyCoastal =
        !chunkPlanCache.contains(coastalChunkKey) && chunkPlanCache.contains(distantOceanChunkKey);
    planVisibleVolumetricTerrainBricks(candidateChunks, {}, explorer, relief, radiusMeters, {0.0, 0.0}, chunkPlanCache,
                                       plannedChunks, requestedBricks);
    const bool clearedReevaluatedSeaIce =
        chunkPlanCache.contains(coastalChunkKey) && chunkPlanCache.at(coastalChunkKey).hasConsolidatedSeaIce;

    const bool passed = drawdownCachedCorrectly && refillInvalidatedOnlyCoastal && refilledReevaluatedSeaIce &&
                        reenteredDrawdown && clearInvalidatedOnlyCoastal && clearedReevaluatedSeaIce;
    if (!passed) {
        std::fprintf(stderr,
                     "[volumetric-terrain] chunkPlanCache drawdown rebound/isolation FAILED "
                     "(drawdown=%d refillInv=%d refillIce=%d reenter=%d clearInv=%d clearIce=%d)\n",
                     drawdownCachedCorrectly ? 1 : 0, refillInvalidatedOnlyCoastal ? 1 : 0,
                     refilledReevaluatedSeaIce ? 1 : 0, reenteredDrawdown ? 1 : 0, clearInvalidatedOnlyCoastal ? 1 : 0,
                     clearedReevaluatedSeaIce ? 1 : 0);
        return false;
    }
    std::printf("[volumetric-terrain] chunkPlanCache drawdown rebound & 400 m ocean isolation PASS\n");
    return true;
}

} // namespace derivean::application::test
