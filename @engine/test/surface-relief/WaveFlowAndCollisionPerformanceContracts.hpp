#pragma once

#include "planet-run/schema/PlanetModel.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <map>
#include <memory>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace detail {

[[nodiscard]] inline bool verifyWaveExposureCacheHysteresisAndAgeContract() {
    using namespace surfaceExplorer;
    using namespace surfaceFlowPatch;

    constexpr std::uint32_t side = 128U;
    constexpr std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    LocalSurfaceFlowSnapshot snapshot{};
    snapshot.fluidKind = SurfaceFlowFluidKind::Water;
    snapshot.centerDirectionUnit = {0.0, 1.0, 0.0};
    snapshot.eastAxisUnit = {1.0, 0.0, 0.0};
    snapshot.southAxisUnit = {0.0, 0.0, 1.0};
    snapshot.planetRadiusMeters = 6.371e6;
    snapshot.gridSideCells = side;
    snapshot.cellSpacingMeters = 2.0;
    snapshot.halfExtentMeters = 128.0;
    snapshot.worldCrustSeed = 77U;
    snapshot.sessionElapsedSeconds = 0.0;
    snapshot.surfaceElevationMeters.assign(cellCount, 0.0);
    snapshot.mobileDepthMeters.assign(cellCount, 4.0f);
    for (std::uint32_t row = 20U; row < 108U; ++row) {
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 60U] = 0.06f;
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 61U] = 0.04f;
    }

    PatchOceanWaveForcingState forcing{};
    forcing.valid = true;
    forcing.dominantWaveDirectionUnit = snapshot.eastAxisUnit;

    computeSnapshotWaveExposureAndFoam(forcing, snapshot);
    const std::vector<float> baselineExposure = snapshot.waveExposureFraction;

    // 1. Within < 0.25 s, swash cells oscillating inside [0.02, 0.08] m + <= 0.5% hard flips must hit the cache,
    //    while breaking foam still updates fresh on the new steep surface crest.
    snapshot.sessionElapsedSeconds = 0.05;
    for (std::uint32_t row = 20U; row < 108U; ++row) {
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 60U] = 0.03f;
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 61U] = 0.07f;
    }
    for (std::uint32_t row = 30U; row < 50U; ++row) {
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 40U] = 0.0f;
    }
    snapshot.surfaceElevationMeters[static_cast<std::size_t>(64U) * side + 32U] = 1.6;
    computeSnapshotWaveExposureAndFoam(forcing, snapshot);
    if (snapshot.waveExposureFraction != baselineExposure ||
        !(snapshot.breakingFoamFraction[static_cast<std::size_t>(64U) * side + 32U] > 0.5f)) {
        std::fprintf(stderr, "[FAIL] WaveExposureCache: hysteresis/flicker tolerance missed cache or stale foam\n");
        return false;
    }

    // 2. When > 0.5% (> 81 cells on 128x128) cross hysteresis, exposure must recompute immediately even at < 0.25 s.
    snapshot.sessionElapsedSeconds = 0.10;
    for (std::uint32_t row = 10U; row < 118U; ++row) {
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 40U] = 0.0f;
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 41U] = 0.0f;
    }
    computeSnapshotWaveExposureAndFoam(forcing, snapshot);
    const std::vector<float> barrierExposure = snapshot.waveExposureFraction;
    if (barrierExposure == baselineExposure || !(barrierExposure[static_cast<std::size_t>(64U) * side + 44U] < 0.10f)) {
        std::fprintf(stderr, "[FAIL] WaveExposureCache: >0.5%% barrier change failed to recompute exposure\n");
        return false;
    }

    // 3. After >= 0.25 s of simulation time, even a small (< 0.5%) topology change triggers a clean canonical refresh.
    snapshot.sessionElapsedSeconds = 0.35;
    for (std::uint32_t row = 60U; row < 68U; ++row) {
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 40U] = 4.0f;
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 41U] = 4.0f;
    }
    computeSnapshotWaveExposureAndFoam(forcing, snapshot);
    if (snapshot.waveExposureFraction == barrierExposure ||
        !(snapshot.waveExposureFraction[static_cast<std::size_t>(64U) * side + 44U] > 0.50f)) {
        std::fprintf(stderr, "[FAIL] WaveExposureCache: >=0.25 s age refresh failed to update exposure\n");
        return false;
    }

    // 4. Rewinding simulation time to t = 0.0 s (deterministic replay) invalidates cache and reproduces baseline.
    snapshot.sessionElapsedSeconds = 0.0;
    snapshot.surfaceElevationMeters.assign(cellCount, 0.0);
    snapshot.mobileDepthMeters.assign(cellCount, 4.0f);
    for (std::uint32_t row = 20U; row < 108U; ++row) {
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 60U] = 0.06f;
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 61U] = 0.04f;
    }
    computeSnapshotWaveExposureAndFoam(forcing, snapshot);
    if (snapshot.waveExposureFraction != baselineExposure) {
        std::fprintf(stderr, "[FAIL] WaveExposureCache: deterministic replay at t=0.0 did not match baseline\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyParallelBaseOverlayAndTopUpCapContract() {
    using namespace surfaceFlowPatch;

    // 1. Synchronous top-up cap enforces <= 0.10 s (at most 2 canonical 0.05 s substeps).
    PreparedSurfaceFlowDomain syntheticDomain{};
    LocalSurfaceFlowPatch activeTile{};
    activeTile.hasActiveMobileFlow = true;
    activeTile.tileKey.sourceRunIdentity = 1U;
    activeTile.tileKey.sourceMatterRevision = 1U;
    activeTile.localElapsedSeconds = 10.00;
    syntheticDomain.activeTileKey = activeTile.tileKey;
    syntheticDomain.tiles.push_back(activeTile);
    if (maximumPollSynchronousTopUpSeconds > 0.10 + 1.0e-9 ||
        preparedSurfaceFlowDomainExceedsSyncTopUpBudget(syntheticDomain, activeTile.tileKey, 10.10) ||
        !preparedSurfaceFlowDomainExceedsSyncTopUpBudget(syntheticDomain, activeTile.tileKey, 10.15)) {
        std::fprintf(stderr, "[FAIL] SurfaceFlowTopUpCap: synchronous top-up cap contract violated\n");
        return false;
    }

    // 2. Parallel populateNeighborhoodBaseOverlay produces bit-identical output to serial execution.
    core::WorkQueue workerQueue{4U};
    planetRun::Configuration configuration{};
    configuration.surfaceRefinements = 1U;
    auto initialized = planetRun::PlanetModel::initialize(configuration, 1U, {}, workerQueue);
    if (!initialized || !*initialized || !(*initialized)->sample) {
        std::fprintf(stderr, "[FAIL] ParallelBaseOverlay: PlanetModel::initialize failed\n");
        return false;
    }
    const auto& snapshot = *initialized;
    const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
    const auto baseClock = snapshot->sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteDirection{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey tileKey =
        quantizeWorldSurfaceFlowTileKey(snapshot->runIdentity, snapshot->revision(), siteDirection, radiusMeters);
    const glm::dvec3 tileCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, radiusMeters);

    LocalSurfaceFlowPatch serialPatch{};
    serialPatch.tileKey = tileKey;
    initializeLocalSurfaceFlowPatch(serialPatch, *snapshot, tileCenter, baseClock, nullptr, 0U, false, false);
    LocalSurfaceFlowPatch parallelPatch = serialPatch;

    std::map<std::uint32_t, AuthoritativeFlowColumnData> serialColumns;
    std::map<std::uint32_t, AuthoritativeFlowColumnData> parallelColumns;
    const bool serialSucceeded =
        populateNeighborhoodBaseOverlay(serialPatch, *snapshot, serialColumns, nullptr, nullptr);
    const bool parallelSucceeded =
        populateNeighborhoodBaseOverlay(parallelPatch, *snapshot, parallelColumns, nullptr, &workerQueue);
    const bool bitExact =
        serialSucceeded && parallelSucceeded &&
        serialPatch.neighborhoodBaseOverlay.surfaceElevationMeters ==
            parallelPatch.neighborhoodBaseOverlay.surfaceElevationMeters &&
        serialPatch.neighborhoodBaseOverlay.temperatureKelvin ==
            parallelPatch.neighborhoodBaseOverlay.temperatureKelvin &&
        serialPatch.neighborhoodBaseOverlay.liquidMassFraction ==
            parallelPatch.neighborhoodBaseOverlay.liquidMassFraction &&
        serialPatch.neighborhoodBaseOverlay.mobileDepthMeters ==
            parallelPatch.neighborhoodBaseOverlay.mobileDepthMeters &&
        serialPatch.neighborhoodBaseOverlay.matteAlbedoRgb == parallelPatch.neighborhoodBaseOverlay.matteAlbedoRgb;
    if (!bitExact) {
        std::fprintf(stderr, "[FAIL] ParallelBaseOverlay: parallel output differed from serial\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifySurfacePlayerCollisionWaterInvalidationContract() {
    using namespace surfaceExplorer;

    constexpr double radiusMeters = 6.371e6;
    SurfaceExplorer explorer{};
    explorer.up = {0.0, 1.0, 0.0};
    explorer.east = {1.0, 0.0, 0.0};
    explorer.south = {0.0, 0.0, 1.0};
    explorer.flying = true;
    explorer.altitudeMeters = 6.0;

    auto makeFlowSnapshot = [&](SurfaceFlowFluidKind fluidKind, std::uint64_t patchRevision) {
        auto flow = std::make_shared<LocalSurfaceFlowSnapshot>();
        flow->fluidKind = fluidKind;
        flow->centerDirectionUnit = explorer.up;
        flow->eastAxisUnit = explorer.east;
        flow->southAxisUnit = explorer.south;
        flow->planetRadiusMeters = radiusMeters;
        flow->minimumNormalDot = 0.0;
        flow->gridSideCells = 4U;
        flow->cellSpacingMeters = 2.0;
        flow->halfExtentMeters = 4.0;
        flow->hasActiveMobileFlow = true;
        flow->patchRevision = patchRevision;
        flow->surfaceElevationMeters.assign(16U, 0.0);
        flow->temperatureKelvin.assign(16U, fluidKind == SurfaceFlowFluidKind::Water ? 288.0f : 1500.0f);
        flow->bulkTemperatureKelvin.assign(16U, fluidKind == SurfaceFlowFluidKind::Water ? 288.0f : 1500.0f);
        flow->liquidMassFraction.assign(16U, 1.0f);
        flow->mobileDepthMeters.assign(16U, 4.0f);
        flow->matteAlbedoRgb.assign(16U, glm::vec3{0.05f, 0.10f, 0.16f});
        flow->initialWaterMask.assign(16U, fluidKind == SurfaceFlowFluidKind::Water ? 1U : 0U);
        return flow;
    };

    // 1. Liquid water wave ticks without sea ice must NEVER invalidate & rebuild Jolt terrain collision tiles.
    SurfaceRelief waterRelief{};
    waterRelief.reference = makeSurfaceVoxelColumn(0.0);
    waterRelief.baseRevision = 1U;
    waterRelief.revision = 1U;
    waterRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Water, 1U);

    SurfacePlayerCollision collision{};
    static_cast<void>(collision.move(explorer, &waterRelief, radiusMeters, {0.0, 6.0, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    const std::uint64_t rebuildsAfterInitialization = collision.terrainRebuildCount();
    for (std::uint64_t tick = 2U; tick <= 12U; ++tick) {
        waterRelief.revision = tick;
        waterRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Water, tick);
        static_cast<void>(collision.move(explorer, &waterRelief, radiusMeters, {0.0, 6.0, 0.0}, {0.0, 0.0, 0.0}, 0.0,
                                         0.0, false, 9.81, 0.016));
    }
    if (rebuildsAfterInitialization != 1U || collision.terrainRebuildCount() != 1U) {
        std::fprintf(stderr,
                     "[FAIL] SurfacePlayerCollision: liquid water wave ticks rebuilt collision (%llu -> %llu)\n",
                     static_cast<unsigned long long>(rebuildsAfterInitialization),
                     static_cast<unsigned long long>(collision.terrainRebuildCount()));
        return false;
    }

    // 2. Magma flow ticks MUST still invalidate & rebuild overlapping Jolt collision tiles.
    waterRelief.revision = 20U;
    waterRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Magma, 20U);
    static_cast<void>(collision.move(explorer, &waterRelief, radiusMeters, {0.0, 6.0, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    const std::uint64_t rebuildsAfterMagmaOne = collision.terrainRebuildCount();
    waterRelief.revision = 21U;
    waterRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Magma, 21U);
    static_cast<void>(collision.move(explorer, &waterRelief, radiusMeters, {0.0, 6.0, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    if (collision.terrainRebuildCount() <= rebuildsAfterMagmaOne) {
        std::fprintf(stderr, "[FAIL] SurfacePlayerCollision: magma flow tick failed to rebuild collision\n");
        return false;
    }

    // 3. Polar sea ice: flying > 2.5 m above sea ice skips wave-tick rebuilds; within <= 2.5 m DOES rebuild.
    auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(1U, radiusMeters, 0U);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(std::move(grid));
    const std::size_t cellCount = planetary->grid->totalCellCount;
    planetary->referenceRadiusMeters = radiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = 1U;
    planetary->cellElevationsMeters.assign(cellCount, -10.0);
    planetary->cellHorizonElevationsMeters.assign(cellCount, -10.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-10.0));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 265.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.2f, 0.2f, 0.2f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 10.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.95f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 1.5f);
    planetary->hasAuthoritativeSurfaceWater = true;
    planetary->hasAuthoritativeSeaIce = true;

    SurfaceRelief icyRelief{};
    icyRelief.reference = makeSurfaceVoxelColumn(0.0);
    icyRelief.planetaryCells = planetary;
    icyRelief.baseRevision = 2U;
    icyRelief.revision = 30U;
    icyRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Water, 30U);

    static_cast<void>(collision.move(explorer, &icyRelief, radiusMeters, {0.0, 10.0, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    const std::uint64_t rebuildsHighOverIce = collision.terrainRebuildCount();
    icyRelief.revision = 31U;
    icyRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Water, 31U);
    static_cast<void>(collision.move(explorer, &icyRelief, radiusMeters, {0.0, 10.0, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    if (collision.terrainRebuildCount() != rebuildsHighOverIce) {
        std::fprintf(stderr, "[FAIL] SurfacePlayerCollision: flying 10 m above sea ice rebuilt collision on wave\n");
        return false;
    }

    explorer.altitudeMeters = 0.5;
    icyRelief.revision = 32U;
    icyRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Water, 32U);
    static_cast<void>(collision.move(explorer, &icyRelief, radiusMeters, {0.0, 0.5, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    const std::uint64_t rebuildsNearIce = collision.terrainRebuildCount();
    icyRelief.revision = 33U;
    icyRelief.localFlow = makeFlowSnapshot(SurfaceFlowFluidKind::Water, 33U);
    static_cast<void>(collision.move(explorer, &icyRelief, radiusMeters, {0.0, 0.5, 0.0}, {0.0, 0.0, 0.0}, 0.0, 0.0,
                                     false, 9.81, 0.016));
    if (!(rebuildsNearIce > rebuildsHighOverIce) || !(collision.terrainRebuildCount() > rebuildsNearIce)) {
        std::fprintf(stderr, "[FAIL] SurfacePlayerCollision: standing <=2.5 m from sea ice failed to refresh\n");
        return false;
    }
    return true;
}

} // namespace detail

[[nodiscard]] inline bool checkWaveFlowAndCollisionPerformanceContracts() {
    return detail::verifyWaveExposureCacheHysteresisAndAgeContract() &&
           detail::verifyParallelBaseOverlayAndTopUpCapContract() &&
           detail::verifySurfacePlayerCollisionWaterInvalidationContract();
}

} // namespace derivean::engine::test
