#pragma once

#include "jolt/service/JoltLibrary.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <Jolt/Physics/Collision/Shape/SubShapeID.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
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

    // 5. A non-finite (NaN) timestamp must never latch a poisoned cache entry onto subsequent finite timestamps.
    snapshot.sessionElapsedSeconds = std::numeric_limits<double>::quiet_NaN();
    computeSnapshotWaveExposureAndFoam(forcing, snapshot);
    snapshot.sessionElapsedSeconds = 0.05;
    for (std::uint32_t row = 10U; row < 118U; ++row) {
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 40U] = 0.0f;
        snapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + 41U] = 0.0f;
    }
    computeSnapshotWaveExposureAndFoam(forcing, snapshot);
    if (!(snapshot.waveExposureFraction[static_cast<std::size_t>(64U) * side + 44U] < 0.10f)) {
        std::fprintf(stderr, "[FAIL] WaveExposureCache: NaN timestamp latched stale cached exposure\n");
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

    // 3. Catch-up worker dry-domain top-up non-wedging & cancelled-domain re-request non-dropping.
    const WorldSurfaceFlowTileKey domainIdentityKey = canonicalDomainIdentityKey(tileKey, radiusMeters);
    auto makeDryPreparedDomain = [&]() {
        PreparedSurfaceFlowDomain dryDomain{};
        LocalSurfaceFlowPatch dryTile{};
        dryTile.tileKey = tileKey;
        dryTile.hasActiveMobileFlow = false;
        dryTile.localElapsedSeconds = 0.0;
        dryDomain.activeTileKey = tileKey;
        dryDomain.tiles.push_back(std::move(dryTile));
        return dryDomain;
    };
    auto waitForCompletedCatchUp = [](SurfaceFlowTileCatchUpWorker& worker) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
        while (std::chrono::steady_clock::now() < deadline) {
            if (auto completed = worker.takeCompletedCatchUp(); completed) {
                return completed;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        return std::optional<CompletedSurfaceFlowDomainCatchUp>{};
    };

    SurfaceFlowTileCatchUpWorker worker{};
    worker.requestPreparedDomainTopUp(tileKey, domainIdentityKey, makeDryPreparedDomain(), 12.0);
    if (worker.hasInFlightWork() || !worker.hasReadyDomain(domainIdentityKey) || !worker.hasPendingWork()) {
        std::fprintf(stderr, "[FAIL] CatchUpWorker: dry-domain top-up wedged in-flight/ready flags\n");
        return false;
    }
    const auto takenDry = worker.takeCompletedCatchUp();
    if (!takenDry || takenDry->requiresBackgroundTopUp || takenDry->tileKey != tileKey || worker.hasPendingWork() ||
        worker.hasInFlightWork()) {
        std::fprintf(stderr, "[FAIL] CatchUpWorker: dry-domain top-up failed immediate adoption\n");
        return false;
    }

    worker.requestCatchUp(snapshot, tileKey, std::nullopt, 5.0, false);
    worker.cancelIfDomainMatches(domainIdentityKey);
    worker.requestCatchUp(snapshot, tileKey, std::nullopt, 6.0, false);
    if (!worker.hasPendingWork()) {
        std::fprintf(stderr, "[FAIL] CatchUpWorker: re-request after cancelIfDomainMatches dropped pending state\n");
        return false;
    }
    const auto completedAfterCancel = waitForCompletedCatchUp(worker);
    if (!completedAfterCancel || completedAfterCancel->domainIdentityKey != domainIdentityKey ||
        completedAfterCancel->tileKey != tileKey) {
        std::fprintf(stderr, "[FAIL] CatchUpWorker: re-request after cancelIfDomainMatches never completed\n");
        return false;
    }

    worker.requestCatchUp(snapshot, tileKey, std::nullopt, 5.0, false);
    std::this_thread::yield();
    worker.requestPreparedDomainTopUp(tileKey, domainIdentityKey, makeDryPreparedDomain(), 7.0);
    const auto adoptedDryAfterInterrupt = worker.takeCompletedCatchUp();
    if (!adoptedDryAfterInterrupt || adoptedDryAfterInterrupt->tileKey != tileKey) {
        std::fprintf(stderr, "[FAIL] CatchUpWorker: dry top-up interrupting active job failed immediate adoption\n");
        return false;
    }
    worker.requestCatchUp(snapshot, tileKey, std::nullopt, 8.0, false);
    const auto completedAfterInterrupt = waitForCompletedCatchUp(worker);
    if (!completedAfterInterrupt || completedAfterInterrupt->domainIdentityKey != domainIdentityKey ||
        completedAfterInterrupt->tileKey != tileKey) {
        std::fprintf(stderr, "[FAIL] CatchUpWorker: re-request after top-up interruption was dropped\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline std::shared_ptr<surfaceExplorer::PlanetarySurfaceRelief> makeUniformTestPlanetaryRelief(
    double radiusMeters, bool hasSurfaceWater, bool hasSeaIce) {
    using namespace surfaceExplorer;
    auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(1U, radiusMeters, 0U);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(std::move(grid));
    const std::size_t cellCount = planetary->grid->totalCellCount;
    planetary->referenceRadiusMeters = radiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = 1U;
    const double bedElevationMeters = hasSurfaceWater ? -10.0 : 0.0;
    planetary->cellElevationsMeters.assign(cellCount, bedElevationMeters);
    planetary->cellHorizonElevationsMeters.assign(cellCount, bedElevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(bedElevationMeters));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, hasSeaIce ? 265.0f : 288.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.2f, 0.2f, 0.2f});
    if (hasSurfaceWater) {
        planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 10.0f);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        planetary->hasAuthoritativeSurfaceWater = true;
    }
    if (hasSeaIce) {
        planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.95f);
        planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 1.5f);
        planetary->hasAuthoritativeSeaIce = true;
    }
    return planetary;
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
    SurfaceRelief icyRelief{};
    icyRelief.reference = makeSurfaceVoxelColumn(0.0);
    icyRelief.planetaryCells = makeUniformTestPlanetaryRelief(radiusMeters, true, true);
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

    // 4. Flight over liquid ocean and dry-beach walking must NOT bake transient wave crests into static Jolt tiles,
    //    while walking (!explorer.flying) directly in shallow liquid surf MUST invalidate and track live water.
    auto makeSizedWaterFlow = [&](std::uint32_t side, double surfaceElevationMeters, std::uint64_t patchRevision,
                                  std::uint32_t wetColumnLimit) {
        const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        auto flow = std::make_shared<LocalSurfaceFlowSnapshot>();
        flow->fluidKind = SurfaceFlowFluidKind::Water;
        flow->centerDirectionUnit = explorer.up;
        flow->eastAxisUnit = explorer.east;
        flow->southAxisUnit = explorer.south;
        flow->planetRadiusMeters = radiusMeters;
        flow->minimumNormalDot = 0.0;
        flow->gridSideCells = side;
        flow->cellSpacingMeters = 2.0;
        flow->halfExtentMeters = static_cast<double>(side);
        flow->edgeBlendMarginMeters = 0.0;
        flow->hasActiveMobileFlow = true;
        flow->patchRevision = patchRevision;
        flow->surfaceElevationMeters.assign(cellCount, 0.0);
        flow->temperatureKelvin.assign(cellCount, 288.0f);
        flow->bulkTemperatureKelvin.assign(cellCount, 288.0f);
        flow->liquidMassFraction.assign(cellCount, 1.0f);
        flow->mobileDepthMeters.assign(cellCount, 0.0f);
        flow->matteAlbedoRgb.assign(cellCount, glm::vec3{0.05f, 0.10f, 0.16f});
        flow->initialWaterMask.assign(cellCount, 0U);
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < wetColumnLimit; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                flow->surfaceElevationMeters[cellIndex] = surfaceElevationMeters;
                flow->mobileDepthMeters[cellIndex] = 4.0f;
                flow->initialWaterMask[cellIndex] = 1U;
            }
        }
        return flow;
    };

    // 4a. Flight over ice-free ocean with a +3.0 m transient wave crest must not bake the crest into static Jolt.
    SurfaceRelief liquidOceanRelief{};
    liquidOceanRelief.reference = makeSurfaceVoxelColumn(0.0);
    liquidOceanRelief.planetaryCells = makeUniformTestPlanetaryRelief(radiusMeters, true, false);
    liquidOceanRelief.baseRevision = 3U;
    liquidOceanRelief.revision = 50U;
    liquidOceanRelief.localFlow = makeSizedWaterFlow(16U, 3.0, 50U, 16U);

    explorer.flying = true;
    explorer.grounded = false;
    explorer.altitudeMeters = 2.0;
    const auto flightThroughCrest = collision.move(explorer, &liquidOceanRelief, radiusMeters, {0.0, 2.0, 0.0},
                                                   {4.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.25);
    const std::uint64_t rebuildsAfterFlightInitialization = collision.terrainRebuildCount();
    liquidOceanRelief.revision = 51U;
    liquidOceanRelief.localFlow = makeSizedWaterFlow(16U, 3.5, 51U, 16U);
    static_cast<void>(collision.move(explorer, &liquidOceanRelief, radiusMeters, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0}, 0.0,
                                     0.0, false, 9.81, 0.016));
    if (flightThroughCrest.onGround || flightThroughCrest.feetMeters.x < 0.9 ||
        std::abs(flightThroughCrest.feetMeters.y - 2.0) > 0.05 ||
        collision.terrainRebuildCount() != rebuildsAfterFlightInitialization) {
        std::fprintf(stderr,
                     "[FAIL] SurfacePlayerCollision: flight baked transient ocean wave crest or rebuilt on wave\n");
        return false;
    }

    // 4b. Walking on dry beach (x = +3.5 m, dry columns >= 8) next to an offshore +3.0 m wave crest (x <= -1.0 m,
    //     columns < 8) must trigger 0 wave-tick rebuilds AND never freeze the +3.0 m wave crest into cached Jolt tiles.
    SurfaceRelief dryBeachRelief{};
    dryBeachRelief.reference = makeSurfaceVoxelColumn(0.0);
    dryBeachRelief.planetaryCells = makeUniformTestPlanetaryRelief(radiusMeters, false, false);
    dryBeachRelief.baseRevision = 4U;
    dryBeachRelief.revision = 60U;
    dryBeachRelief.localFlow = makeSizedWaterFlow(16U, 3.0, 60U, 8U);

    explorer.flying = false;
    explorer.grounded = true;
    explorer.altitudeMeters = 0.0;
    const auto dryBeachStep = collision.move(explorer, &dryBeachRelief, radiusMeters, {3.5, 0.0, 0.0}, {0.0, 0.0, 0.0},
                                             0.0, 0.0, false, 9.81, 0.05);
    const std::uint64_t rebuildsOnDryBeach = collision.terrainRebuildCount();
    for (std::uint64_t tick = 61U; tick <= 65U; ++tick) {
        dryBeachRelief.revision = tick;
        dryBeachRelief.localFlow = makeSizedWaterFlow(16U, 3.0 + 0.1 * static_cast<double>(tick - 60U), tick, 8U);
        static_cast<void>(collision.move(explorer, &dryBeachRelief, radiusMeters, {3.5, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0.0,
                                         0.0, false, 9.81, 0.05));
    }
    explorer.flying = true;
    explorer.grounded = false;
    explorer.altitudeMeters = 1.5;
    const auto probeCachedOffshoreTile = collision.move(explorer, &dryBeachRelief, radiusMeters, {0.5, 1.5, 0.0},
                                                        {-10.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.25);
    if (!dryBeachStep.onGround || std::abs(dryBeachStep.feetMeters.y) > 0.20 ||
        collision.terrainRebuildCount() != rebuildsOnDryBeach || probeCachedOffshoreTile.onGround ||
        probeCachedOffshoreTile.feetMeters.x > -1.5) {
        std::fprintf(stderr,
                     "[FAIL] SurfacePlayerCollision: dry-beach walking rebuilt on waves or froze ghost wave crest "
                     "(rebuilds=%llu->%llu probeX=%.3f)\n",
                     static_cast<unsigned long long>(rebuildsOnDryBeach),
                     static_cast<unsigned long long>(collision.terrainRebuildCount()),
                     probeCachedOffshoreTile.feetMeters.x);
        return false;
    }

    // 4c. Walking (!explorer.flying) directly in shallow liquid surf MUST invalidate and stay consistent with live
    //     water elevation updates, then scrub cleanly when taking off into flight.
    explorer.flying = false;
    explorer.grounded = true;
    explorer.altitudeMeters = 0.0;
    liquidOceanRelief.revision = 70U;
    liquidOceanRelief.localFlow = makeSizedWaterFlow(16U, 0.50, 70U, 16U);
    const auto surfStepLow = collision.move(explorer, &liquidOceanRelief, radiusMeters, {0.0, 0.55, 0.0},
                                            {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.05);
    const std::uint64_t rebuildsSurfLow = collision.terrainRebuildCount();
    liquidOceanRelief.revision = 71U;
    liquidOceanRelief.localFlow = makeSizedWaterFlow(16U, 1.25, 71U, 16U);
    const auto surfStepHigh = collision.move(explorer, &liquidOceanRelief, radiusMeters, {0.0, 1.30, 0.0},
                                             {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.05);
    const std::uint64_t rebuildsSurfHigh = collision.terrainRebuildCount();
    if (!surfStepLow.onGround || std::abs(surfStepLow.feetMeters.y - 0.50) > 0.30 || !surfStepHigh.onGround ||
        std::abs(surfStepHigh.feetMeters.y - 1.25) > 0.30 || !(rebuildsSurfHigh > rebuildsSurfLow)) {
        const double sampledHigh = sampleSurfaceReliefElevationMeters(liquidOceanRelief, explorer.up);
        std::fprintf(stderr,
                     "[FAIL] SurfacePlayerCollision: walking in shallow surf failed to track live water "
                     "(lowY=%.3f lowGround=%d highY=%.3f highGround=%d sampledHigh=%.3f rebuilds=%llu->%llu)\n",
                     surfStepLow.feetMeters.y, static_cast<int>(surfStepLow.onGround), surfStepHigh.feetMeters.y,
                     static_cast<int>(surfStepHigh.onGround), sampledHigh,
                     static_cast<unsigned long long>(rebuildsSurfLow),
                     static_cast<unsigned long long>(rebuildsSurfHigh));
        return false;
    }

    explorer.flying = true;
    explorer.grounded = false;
    explorer.altitudeMeters = 2.0;
    liquidOceanRelief.revision = 72U;
    liquidOceanRelief.localFlow = makeSizedWaterFlow(16U, 3.0, 72U, 16U);
    const auto takeoffScrubStep = collision.move(explorer, &liquidOceanRelief, radiusMeters, {0.0, 2.0, 0.0},
                                                 {4.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.25);
    const std::uint64_t rebuildsAfterTakeoff = collision.terrainRebuildCount();
    liquidOceanRelief.revision = 73U;
    liquidOceanRelief.localFlow = makeSizedWaterFlow(16U, 3.5, 73U, 16U);
    static_cast<void>(collision.move(explorer, &liquidOceanRelief, radiusMeters, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0}, 0.0,
                                     0.0, false, 9.81, 0.016));
    if (takeoffScrubStep.onGround || takeoffScrubStep.feetMeters.x < 0.9 ||
        !(rebuildsAfterTakeoff > rebuildsSurfHigh) || collision.terrainRebuildCount() != rebuildsAfterTakeoff) {
        std::fprintf(stderr, "[FAIL] SurfacePlayerCollision: takeoff from surf failed to scrub baked water tiles\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifySeismicBranchFissureAnchoringContract() {
    constexpr double radiusMeters = 6.371e6;
    const glm::dvec3 centerUnit{0.0, 1.0, 0.0};
    const glm::dvec3 strikeUnit{1.0, 0.0, 0.0};
    seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
    elasticProperties.surfaceMatteAlbedoRgb = {0.34f, 0.27f, 0.20f};
    seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{};
    dryMelt.surfaceSkinTemperatureKelvin = 285.0;
    seismicMechanics::PersistentSeismicFissureEdit mainOnly = seismicMechanics::buildBrittleSeismicFissureEdit(
        12'345U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, centerUnit, strikeUnit, radiusMeters, 6.2,
        elasticProperties, dryMelt);
    mainOnly.halfLengthMeters = 30.0;
    mainOnly.maximumHalfWidthMeters = 0.85;
    mainOnly.maximumDepthMeters = 3.25;
    mainOnly.branchHalfLengthMeters = 0.0;

    const glm::dvec3 actualStrikeUnit = mainOnly.strikeAxisUnit;
    const glm::dvec3 actualCrossUnit = mainOnly.crossAxisUnit;
    const auto probeDepth = [&](const seismicMechanics::LiveSeismicLedger& ledger, double alongMeters,
                                double crossMeters) noexcept -> double {
        const glm::dvec3 direction = glm::normalize(centerUnit + actualStrikeUnit * (alongMeters / radiusMeters) +
                                                    actualCrossUnit * (crossMeters / radiusMeters));
        double elevationMeters = 100.0;
        float temperatureKelvin = 285.0f;
        glm::vec3 albedoRgb = elasticProperties.surfaceMatteAlbedoRgb;
        static_cast<void>(seismicMechanics::applyLiveSeismicLedgerOverlay(ledger, direction, elevationMeters,
                                                                          temperatureKelvin, albedoRgb, false));
        return 100.0 - elevationMeters;
    };

    // Locate a seed and station where main centerline meander exceeds 1.5 * maximumHalfWidthMeters so y = 0 lies in
    // solid rock completely detached from the meandered main cleft.
    double selectedAlongMeters = 0.0;
    double selectedMainCrossMeters = 0.0;
    std::uint64_t selectedSeed = mainOnly.roughnessSeed;
    for (std::uint64_t seedCandidate = 1U; seedCandidate <= 32U; ++seedCandidate) {
        seismicMechanics::PersistentSeismicFissureEdit candidate = mainOnly;
        candidate.roughnessSeed = seedCandidate * 0x9E3779B97F4A7C15ULL;
        seismicMechanics::LiveSeismicLedger candidateLedger{};
        candidateLedger.currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
        if (!candidateLedger.fissures.append(candidate).has_value()) {
            return false;
        }
        for (int alongStep = -18; alongStep <= 18; ++alongStep) {
            const double alongMeters = static_cast<double>(alongStep) * 1.0;
            double deepestDepth = 0.0;
            double deepestCross = 0.0;
            for (int crossStep = -100; crossStep <= 100; ++crossStep) {
                const double crossMeters = static_cast<double>(crossStep) * 0.05;
                const double depthMeters = probeDepth(candidateLedger, alongMeters, crossMeters);
                if (depthMeters > deepestDepth) {
                    deepestDepth = depthMeters;
                    deepestCross = crossMeters;
                }
            }
            if (deepestDepth > 0.5 && std::abs(deepestCross) > std::abs(selectedMainCrossMeters) &&
                probeDepth(candidateLedger, alongMeters, 0.0) <= 0.0) {
                selectedAlongMeters = alongMeters;
                selectedMainCrossMeters = deepestCross;
                selectedSeed = candidate.roughnessSeed;
            }
        }
        if (std::abs(selectedMainCrossMeters) > 1.5 * mainOnly.maximumHalfWidthMeters) {
            break;
        }
    }
    if (!(std::abs(selectedMainCrossMeters) > 1.5 * mainOnly.maximumHalfWidthMeters)) {
        std::fprintf(stderr, "[FAIL] SeismicBranchAnchoring: failed to find large-meander test station (cross=%.3f)\n",
                     selectedMainCrossMeters);
        return false;
    }

    seismicMechanics::PersistentSeismicFissureEdit branched = mainOnly;
    branched.roughnessSeed = selectedSeed;
    branched.branchStartNormalizedAlong = selectedAlongMeters / branched.halfLengthMeters;
    branched.branchHalfLengthMeters = 10.0;
    branched.branchAngleRadians = selectedMainCrossMeters >= 0.0 ? 0.55 : -0.55;
    seismicMechanics::LiveSeismicLedger branchedLedger{};
    branchedLedger.currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    if (!branchedLedger.fissures.append(branched).has_value()) {
        return false;
    }

    const double cosineAngle = std::cos(branched.branchAngleRadians);
    const double sineAngle = std::sin(branched.branchAngleRadians);
    if (probeDepth(branchedLedger, selectedAlongMeters, 0.0) > 0.0) {
        std::fprintf(stderr,
                     "[FAIL] SeismicBranchAnchoring: branch spuriously carved un-meandered axis y=0 (mainCross=%.3f)\n",
                     selectedMainCrossMeters);
        return false;
    }
    for (int stepIndex = 0; stepIndex <= 20; ++stepIndex) {
        const double branchAlongMeters = static_cast<double>(stepIndex) * 0.25;
        double deepestNearRay = 0.0;
        for (int lateralIndex = -12; lateralIndex <= 12; ++lateralIndex) {
            const double lateralMeters = static_cast<double>(lateralIndex) * 0.12;
            const double alongMeters =
                selectedAlongMeters + branchAlongMeters * cosineAngle - lateralMeters * sineAngle;
            const double crossMeters =
                selectedMainCrossMeters + branchAlongMeters * sineAngle + lateralMeters * cosineAngle;
            deepestNearRay = std::max(deepestNearRay, probeDepth(branchedLedger, alongMeters, crossMeters));
        }
        if (!(deepestNearRay > 0.12)) {
            std::fprintf(stderr,
                         "[FAIL] SeismicBranchAnchoring: detached gap at branchAlong=%.2f m (mainCross=%.3f m)\n",
                         branchAlongMeters, selectedMainCrossMeters);
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyContinuousHeightfieldCollisionAndSupportParityContract() {
    using namespace surfaceExplorer;

    const auto joltLibrary = jolt::acquireSharedJoltLibrary();
    constexpr double radiusMeters = 6.371e6;
    constexpr double cellSpacingMeters = 1.0 / static_cast<double>(surfaceCellsPerMeter);
    constexpr int patchWidth = SurfaceCollisionPatch::width;

    // Independent reference mirroring render::world::buildSurfaceIndexGrid() and BakeContinuousHeightfieldChunk:
    // samples float corner elevations on the 0.25 m grid and interpolates across the SW-NE diagonal.
    const auto evaluateRenderedHeightfieldReferenceMeters =
        [&](const SurfaceExplorer& explorer, const SurfaceRelief& relief, glm::dvec2 chartPositionMeters,
            double* oppositeDiagonalMetersOut = nullptr) noexcept -> double {
        const double scaledEast = chartPositionMeters.x * static_cast<double>(surfaceCellsPerMeter);
        const double scaledSouth = chartPositionMeters.y * static_cast<double>(surfaceCellsPerMeter);
        const int cellEast = static_cast<int>(std::floor(scaledEast));
        const int cellSouth = static_cast<int>(std::floor(scaledSouth));
        const double fractionEast = std::clamp(scaledEast - static_cast<double>(cellEast), 0.0, 1.0);
        const double fractionSouth = std::clamp(scaledSouth - static_cast<double>(cellSouth), 0.0, 1.0);
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const auto sampleCorner = [&](int cornerEast, int cornerSouth) noexcept -> double {
            const glm::dvec2 slope = (glm::dvec2{cornerEast, cornerSouth} * cellSpacingMeters) / radiusMeters;
            const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
            double elevationMeters = 0.0;
            static_cast<void>(
                sampleSurfaceReliefWithHint(relief, direction, triangleHint, &elevationMeters, nullptr, nullptr, true));
            return static_cast<double>(static_cast<float>(elevationMeters));
        };
        const double northWestMeters = sampleCorner(cellEast, cellSouth);
        const double northEastMeters = sampleCorner(cellEast + 1, cellSouth);
        const double southWestMeters = sampleCorner(cellEast, cellSouth + 1);
        const double southEastMeters = sampleCorner(cellEast + 1, cellSouth + 1);
        if (oppositeDiagonalMetersOut != nullptr) {
            *oppositeDiagonalMetersOut = (fractionEast >= fractionSouth)
                                             ? (northWestMeters + fractionEast * (northEastMeters - northWestMeters) +
                                                fractionSouth * (southEastMeters - northEastMeters))
                                             : (northWestMeters + fractionEast * (southEastMeters - southWestMeters) +
                                                fractionSouth * (southWestMeters - northWestMeters));
        }
        if (fractionEast + fractionSouth <= 1.0) {
            return northWestMeters + fractionEast * (northEastMeters - northWestMeters) +
                   fractionSouth * (southWestMeters - northWestMeters);
        }
        return southEastMeters + (1.0 - fractionEast) * (southWestMeters - southEastMeters) +
               (1.0 - fractionSouth) * (northEastMeters - southEastMeters);
    };

    const auto verifyPatchVisualToCollisionParity =
        [&](const char* regimeLabel, const SurfaceExplorer& baseExplorer, const SurfaceRelief& relief,
            const std::vector<glm::dvec2>& probePoints, bool requireNonPlanarDiagonalCheck) -> bool {
        SurfaceCollisionPatch patch{};
        std::array<std::array<bool, patchWidth>, patchWidth> fullMask{};
        for (auto& row : fullMask) {
            row.fill(true);
        }
        const glm::ivec2 firstTileCoordinates{-1, -1};
        rebuildSurfaceCollisionPatchTiles(baseExplorer, &relief, radiusMeters, firstTileCoordinates, fullMask, patch);
        JPH::TempAllocatorImplWithMallocFallback allocator{512 * 1024};
        const JPH::RefConst<JPH::Shape> patchShape = buildSurfaceCollisionPatch(patch, allocator);
        const JPH::RefConst<JPH::Shape> centerTileShape =
            buildSurfaceCollisionTile(baseExplorer, &relief, radiusMeters, {0, 0});
        if (!patchShape || !centerTileShape) {
            std::fprintf(stderr, "[FAIL] ContinuousCollisionParity(%s): null Jolt collision shape\n", regimeLabel);
            return false;
        }

        double maximumRaycastErrorMeters = 0.0;
        double maximumSupportErrorMeters = 0.0;
        bool observedNonPlanarDiagonalSeparation = false;
        for (const glm::dvec2& probeMeters : probePoints) {
            double oppositeDiagonalMeters = 0.0;
            const double renderedElevationMeters =
                evaluateRenderedHeightfieldReferenceMeters(baseExplorer, relief, probeMeters, &oppositeDiagonalMeters);
            const double diagonalSeparationMeters = std::abs(renderedElevationMeters - oppositeDiagonalMeters);
            if (diagonalSeparationMeters > 1.0e-3) {
                observedNonPlanarDiagonalSeparation = true;
            }

            const float patchLocalEast = static_cast<float>(
                probeMeters.x - static_cast<double>(firstTileCoordinates.x * smallestSurfaceChunkMeters));
            const float patchLocalSouth = static_cast<float>(
                probeMeters.y - static_cast<double>(firstTileCoordinates.y * smallestSurfaceChunkMeters));
            const float rayStartMeters = static_cast<float>(renderedElevationMeters) + 25.0f;
            const JPH::RayCast patchRay{JPH::Vec3{patchLocalEast, rayStartMeters, patchLocalSouth},
                                        JPH::Vec3{0.0f, -50.0f, 0.0f}};
            JPH::RayCastResult patchHit{};
            if (!patchShape->CastRay(patchRay, JPH::SubShapeIDCreator(), patchHit)) {
                std::fprintf(stderr, "[FAIL] ContinuousCollisionParity(%s): patch raycast missed at (%.3f, %.3f)\n",
                             regimeLabel, probeMeters.x, probeMeters.y);
                return false;
            }
            const double patchRaycastElevationMeters =
                static_cast<double>(rayStartMeters) - 50.0 * static_cast<double>(patchHit.mFraction);
            const double patchRaycastErrorMeters = std::abs(patchRaycastElevationMeters - renderedElevationMeters);
            maximumRaycastErrorMeters = std::max(maximumRaycastErrorMeters, patchRaycastErrorMeters);

            if (probeMeters.x >= 0.0 && probeMeters.x <= static_cast<double>(smallestSurfaceChunkMeters) &&
                probeMeters.y >= 0.0 && probeMeters.y <= static_cast<double>(smallestSurfaceChunkMeters)) {
                const JPH::RayCast tileRay{
                    JPH::Vec3{static_cast<float>(probeMeters.x), rayStartMeters, static_cast<float>(probeMeters.y)},
                    JPH::Vec3{0.0f, -50.0f, 0.0f}};
                JPH::RayCastResult tileHit{};
                if (!centerTileShape->CastRay(tileRay, JPH::SubShapeIDCreator(), tileHit)) {
                    std::fprintf(stderr, "[FAIL] ContinuousCollisionParity(%s): tile raycast missed at (%.3f, %.3f)\n",
                                 regimeLabel, probeMeters.x, probeMeters.y);
                    return false;
                }
                const double tileRaycastElevationMeters =
                    static_cast<double>(rayStartMeters) - 50.0 * static_cast<double>(tileHit.mFraction);
                maximumRaycastErrorMeters =
                    std::max(maximumRaycastErrorMeters, std::abs(tileRaycastElevationMeters - renderedElevationMeters));
            }

            SurfaceExplorer probeExplorer = baseExplorer;
            probeExplorer.chartMeters = probeMeters;
            const double supportElevationMeters =
                readSurfaceExplorerGroundElevationMeters(probeExplorer, radiusMeters, &relief);
            const double supportErrorMeters = std::abs(supportElevationMeters - renderedElevationMeters);
            maximumSupportErrorMeters = std::max(maximumSupportErrorMeters, supportErrorMeters);
            if (!(patchRaycastErrorMeters < 1.0e-4) || !(supportErrorMeters < 1.0e-5)) {
                std::fprintf(stderr,
                             "[FAIL] ContinuousCollisionParity(%s): mismatch at (%.3f, %.3f) rendered=%.6f "
                             "raycast=%.6f support=%.6f rayErr=%.6e supErr=%.6e\n",
                             regimeLabel, probeMeters.x, probeMeters.y, renderedElevationMeters,
                             patchRaycastElevationMeters, supportElevationMeters, patchRaycastErrorMeters,
                             supportErrorMeters);
                return false;
            }
        }
        if (requireNonPlanarDiagonalCheck && !observedNonPlanarDiagonalSeparation) {
            std::fprintf(stderr,
                         "[FAIL] ContinuousCollisionParity(%s): curved probes lacked non-planar diagonal separation\n",
                         regimeLabel);
            return false;
        }
        std::printf("[continuous-collision-parity] %s maxRaycastErr=%.2e m maxSupportErr=%.2e m probes=%zu\n",
                    regimeLabel, maximumRaycastErrorMeters, maximumSupportErrorMeters, probePoints.size());
        return true;
    };

    const std::vector<glm::dvec2> standardProbePoints{
        // Both triangle halves (u+v < 1 and u+v > 1), cell edges, exact corners, and 4 m tile seams.
        {0.05, 0.06},  {0.20, 0.19},  {0.31, 0.42}, {1.06, 0.08},   {1.21, 0.22}, {2.63, 1.87},
        {3.95, 3.92},  {0.00, 1.37},  {4.00, 1.37}, {1.62, 0.00},   {1.62, 4.00}, {4.00, 4.00},
        {-1.15, 2.33}, {5.45, -2.18}, {6.18, 5.72}, {-2.83, -1.94},
    };

    // 1. Steep 30-degree planar ramp across multiple 4 m tiles & tile seams + smooth monotonic walking test.
    auto sharedGrid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(
        world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(1U, radiusMeters, 0U));
    const auto& rampTriangle = sharedGrid->triangles[0U].vertexIndices;
    const core::Vector3Double centroidCore = core::normalizeVector(
        core::addVectors(core::addVectors(core::scaleVector(sharedGrid->cellDirections[rampTriangle[0U]], 1.0 / 3.0),
                                          core::scaleVector(sharedGrid->cellDirections[rampTriangle[1U]], 1.0 / 3.0)),
                         core::scaleVector(sharedGrid->cellDirections[rampTriangle[2U]], 1.0 / 3.0)));
    SurfaceExplorer rampExplorer =
        placeSurfaceExplorer({centroidCore.coordinateX, centroidCore.coordinateY, centroidCore.coordinateZ});
    static_cast<void>(alignTerrainChart(rampExplorer, radiusMeters));
    rampExplorer.chartMeters = {0.0, 0.0};

    const double rampSlopeTangent = std::tan(30.0 * std::numbers::pi / 180.0);
    std::vector<double> rampElevations(sharedGrid->totalCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < sharedGrid->totalCellCount; ++cellIndex) {
        const auto& cellDirection = sharedGrid->cellDirections[cellIndex];
        const glm::dvec3 unitDirection{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double eastCoordinateMeters = glm::dot(unitDirection, rampExplorer.east) * radiusMeters;
        rampElevations[cellIndex] = eastCoordinateMeters * rampSlopeTangent;
    }
    auto rampPlanetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(sharedGrid, radiusMeters, rampElevations, {}, {}, true));
    SurfaceRelief rampRelief{
        .reference = {},
        .planetaryCells = rampPlanetary,
        .baseRevision = 10U,
        .revision = 10U,
    };
    if (!verifyPatchVisualToCollisionParity("30deg-ramp", rampExplorer, rampRelief, standardProbePoints, false)) {
        return false;
    }

    // 2. Curved hills (solidified basalt crust micro-relief) with verified non-planar SW-NE diagonal parity.
    auto curvedPlanetary = std::make_shared<PlanetarySurfaceRelief>(*rampPlanetary);
    curvedPlanetary->planetSeed = 1337U;
    curvedPlanetary->cellSolidifiedBasaltCrustWeight.assign(sharedGrid->totalCellCount, 1.0f);
    refreshPlanetarySurfaceReliefBounds(*curvedPlanetary);
    SurfaceRelief curvedRelief{
        .reference = {},
        .planetaryCells = curvedPlanetary,
        .baseRevision = 11U,
        .revision = 11U,
    };
    std::vector<glm::dvec2> curvedProbePoints = standardProbePoints;
    for (int cellRow = 0; cellRow < 12; ++cellRow) {
        for (int cellColumn = 0; cellColumn < 12; ++cellColumn) {
            curvedProbePoints.emplace_back(static_cast<double>(cellColumn) * cellSpacingMeters + 0.07,
                                           static_cast<double>(cellRow) * cellSpacingMeters + 0.08);
            curvedProbePoints.emplace_back(static_cast<double>(cellColumn) * cellSpacingMeters + 0.19,
                                           static_cast<double>(cellRow) * cellSpacingMeters + 0.18);
        }
    }
    if (!verifyPatchVisualToCollisionParity("curved-basalt-hills", rampExplorer, curvedRelief, curvedProbePoints,
                                            true)) {
        return false;
    }

    // 3. Steep coastal cliff with live seismic fissure/scarp across tile seams.
    auto cliffPlanetary = std::make_shared<PlanetarySurfaceRelief>(*rampPlanetary);
    std::vector<double> cliffElevations(sharedGrid->totalCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < sharedGrid->totalCellCount; ++cellIndex) {
        const auto& cellDirection = sharedGrid->cellDirections[cellIndex];
        const glm::dvec3 unitDirection{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double eastMeters = glm::dot(unitDirection, rampExplorer.east) * radiusMeters;
        cliffElevations[cellIndex] = eastMeters >= 0.0 ? (eastMeters * 1.15) : -35.0;
    }
    cliffPlanetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(sharedGrid, radiusMeters, cliffElevations, {}, {}, true));
    cliffPlanetary->hydrosphere.cellWaterDepthMeters.assign(sharedGrid->totalCellCount, 0.0f);
    cliffPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(sharedGrid->totalCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < sharedGrid->totalCellCount; ++cellIndex) {
        if (cliffElevations[cellIndex] < 0.0) {
            cliffPlanetary->hydrosphere.cellWaterDepthMeters[cellIndex] =
                static_cast<float>(-cliffElevations[cellIndex]);
        }
    }
    refreshPlanetarySurfaceReliefBounds(*cliffPlanetary);
    SurfaceRelief cliffRelief{
        .reference = {},
        .planetaryCells = cliffPlanetary,
        .baseRevision = 12U,
        .revision = 12U,
    };
    if (!verifyPatchVisualToCollisionParity("coastal-cliff", rampExplorer, cliffRelief, standardProbePoints, false)) {
        return false;
    }

    // 4. Walking smoothly up and down both a 30-degree ramp and a 46-degree steep ramp (near Jolt's 50-degree
    //    walkable ceiling) produces smooth monotonic foot altitude across 4 m tile seams with ZERO stair jumps.
    const auto verifyPlanarRampWalk = [&](const char* slopeLabel, double slopeTangent,
                                          const SurfaceRelief& targetRelief, double maximumStepJumpMeters) -> bool {
        SurfaceExplorer walkExplorer = rampExplorer;
        walkExplorer.flying = false;
        walkExplorer.yawRadians = 0.5 * std::numbers::pi - walkExplorer.terrainChartYawOffsetRadians.value_or(0.0);
        walkExplorer.pitchRadians = 0.0;
        settleSurfaceLanding(walkExplorer, radiusMeters, targetRelief);

        SurfacePlayerCollision collision{};
        constexpr double frameSeconds = 1.0 / 60.0;
        const auto readFeetElevationMeters = [&](const SurfaceExplorer& explorer) noexcept -> double {
            return readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &targetRelief) +
                   explorer.altitudeMeters;
        };

        for (int settleStep = 0; settleStep < 4; ++settleStep) {
            advanceSurfaceExplorer(collision, walkExplorer, SurfaceMotion{}, radiusMeters, 9.81, 1000.0, frameSeconds,
                                   &targetRelief);
        }

        const auto verifyDirectionalLeg = [&](const char* directionLabel, double forwardInput, double& travelMetersOut,
                                              double& maximumJumpMetersOut,
                                              double& maximumSlopeDeviationMetersOut) -> bool {
            const double startEastMeters = walkExplorer.chartMeters.x;
            double previousFeetMeters = readFeetElevationMeters(walkExplorer);
            double previousEastMeters = walkExplorer.chartMeters.x;
            maximumJumpMetersOut = 0.0;
            maximumSlopeDeviationMetersOut = 0.0;

            for (int frameIndex = 0; frameIndex < 120; ++frameIndex) {
                SurfaceMotion legMotion{};
                legMotion.forward = forwardInput;
                advanceSurfaceExplorer(collision, walkExplorer, legMotion, radiusMeters, 9.81, 1000.0, frameSeconds,
                                       &targetRelief);
                const double currentFeetMeters = readFeetElevationMeters(walkExplorer);
                const double currentEastMeters = walkExplorer.chartMeters.x;
                const double deltaFeetMeters = currentFeetMeters - previousFeetMeters;
                const double deltaEastMeters = currentEastMeters - previousEastMeters;
                const double expectedLinearDeltaFeetMeters = deltaEastMeters * slopeTangent;
                maximumJumpMetersOut = std::max(maximumJumpMetersOut, std::abs(deltaFeetMeters));
                maximumSlopeDeviationMetersOut =
                    std::max(maximumSlopeDeviationMetersOut, std::abs(deltaFeetMeters - expectedLinearDeltaFeetMeters));
                const bool monotonicityViolated =
                    forwardInput > 0.0 ? (deltaFeetMeters < -1.0e-4) : (frameIndex > 15 && deltaFeetMeters > 1.0e-4);
                if (!walkExplorer.grounded || monotonicityViolated ||
                    std::abs(deltaFeetMeters) > maximumStepJumpMeters) {
                    std::fprintf(stderr,
                                 "[FAIL] ContinuousRampWalk(%s %s): frame=%d grounded=%d deltaFeet=%.6f "
                                 "deltaEast=%.6f\n",
                                 slopeLabel, directionLabel, frameIndex, static_cast<int>(walkExplorer.grounded),
                                 deltaFeetMeters, deltaEastMeters);
                    return false;
                }
                previousFeetMeters = currentFeetMeters;
                previousEastMeters = currentEastMeters;
            }
            travelMetersOut = forwardInput > 0.0 ? (walkExplorer.chartMeters.x - startEastMeters)
                                                 : (startEastMeters - walkExplorer.chartMeters.x);
            if (!(travelMetersOut > 4.5) || !(maximumSlopeDeviationMetersOut < 0.01)) {
                std::fprintf(
                    stderr, "[FAIL] ContinuousRampWalk(%s %s): travel=%.3f m maxJump=%.5f m maxSlopeDev=%.5f m\n",
                    slopeLabel, directionLabel, travelMetersOut, maximumJumpMetersOut, maximumSlopeDeviationMetersOut);
                return false;
            }
            return true;
        };

        double uphillTravelEastMeters = 0.0;
        double maximumUphillFrameJumpMeters = 0.0;
        double maximumUphillSlopeDeviationMeters = 0.0;
        double downhillTravelEastMeters = 0.0;
        double maximumDownhillFrameJumpMeters = 0.0;
        double maximumDownhillSlopeDeviationMeters = 0.0;
        if (!verifyDirectionalLeg("uphill", 1.0, uphillTravelEastMeters, maximumUphillFrameJumpMeters,
                                  maximumUphillSlopeDeviationMeters) ||
            !verifyDirectionalLeg("downhill", -1.0, downhillTravelEastMeters, maximumDownhillFrameJumpMeters,
                                  maximumDownhillSlopeDeviationMeters)) {
            return false;
        }
        std::printf("[continuous-ramp-walk] %s uphill=%.2f m (maxJump=%.4f m dev=%.5f m) "
                    "downhill=%.2f m (maxJump=%.4f m dev=%.5f m)\n",
                    slopeLabel, uphillTravelEastMeters, maximumUphillFrameJumpMeters, maximumUphillSlopeDeviationMeters,
                    downhillTravelEastMeters, maximumDownhillFrameJumpMeters, maximumDownhillSlopeDeviationMeters);
        return true;
    };

    if (!verifyPlanarRampWalk("30deg", rampSlopeTangent, rampRelief, 0.08)) {
        return false;
    }

    const double steepRampSlopeTangent = std::tan(46.0 * std::numbers::pi / 180.0);
    std::vector<double> steepRampElevations(sharedGrid->totalCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < sharedGrid->totalCellCount; ++cellIndex) {
        const auto& cellDirection = sharedGrid->cellDirections[cellIndex];
        const glm::dvec3 unitDirection{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double eastCoordinateMeters = glm::dot(unitDirection, rampExplorer.east) * radiusMeters;
        steepRampElevations[cellIndex] = eastCoordinateMeters * steepRampSlopeTangent;
    }
    auto steepRampPlanetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(sharedGrid, radiusMeters, steepRampElevations, {}, {}, true));
    SurfaceRelief steepRampRelief{
        .reference = {},
        .planetaryCells = steepRampPlanetary,
        .baseRevision = 13U,
        .revision = 13U,
    };
    if (!verifyPatchVisualToCollisionParity("46deg-steep-ramp", rampExplorer, steepRampRelief, standardProbePoints,
                                            false) ||
        !verifyPlanarRampWalk("46deg", steepRampSlopeTangent, steepRampRelief, 0.12)) {
        return false;
    }
    return true;
}

} // namespace detail

[[nodiscard]] inline bool checkWaveFlowAndCollisionPerformanceContracts() {
    return detail::verifyWaveExposureCacheHysteresisAndAgeContract() &&
           detail::verifyParallelBaseOverlayAndTopUpCapContract() &&
           detail::verifySurfacePlayerCollisionWaterInvalidationContract() &&
           detail::verifySeismicBranchFissureAnchoringContract() &&
           detail::verifyContinuousHeightfieldCollisionAndSupportParityContract();
}

} // namespace derivean::engine::test
