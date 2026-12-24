#pragma once

#include "planet-run/schema/PlanetModel.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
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

#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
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

} // namespace detail

[[nodiscard]] inline bool checkWaveFlowAndCollisionPerformanceContracts() {
    return detail::verifyWaveExposureCacheHysteresisAndAgeContract() &&
           detail::verifyParallelBaseOverlayAndTopUpCapContract() &&
           detail::verifySurfacePlayerCollisionWaterInvalidationContract() &&
           detail::verifySeismicBranchFissureAnchoringContract();
}

} // namespace derivean::engine::test
