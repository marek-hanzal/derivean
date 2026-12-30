#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "planet-run/schema/PlanetModel.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <stop_token>
#include <thread>

namespace derivean::engine::test::detail {

bool verifySurfaceFlowCancellationAndMesoscaleFilterContract() {
    using namespace derivean::engine::planetRun;
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::surfaceFlowPatch;

    core::WorkQueue workerQueue{4U};
    Configuration wetConfiguration{};
    wetConfiguration.surfaceRefinements = 1U;
    auto wetSnapshot = PlanetModel::initialize(wetConfiguration, 1U, {}, workerQueue);
    if (!wetSnapshot || !*wetSnapshot || !(*wetSnapshot)->sample) {
        std::fprintf(stderr, "[FAIL] CatchUpWorkerCancellation: PlanetModel::initialize failed\n");
        return false;
    }
    const double wetRadiusMeters = (*wetSnapshot)->reference.meanSurfaceRadiusMeters;
    const auto baseClock = (*wetSnapshot)->sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 wetDirection{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey tileKey = quantizeWorldSurfaceFlowTileKey(
        (*wetSnapshot)->runIdentity, (*wetSnapshot)->revision(), wetDirection, wetRadiusMeters);
    const glm::dvec3 tileCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, wetRadiusMeters);

    // 1. Pre-cancelled std::stop_token aborts base overlay and private domain catch-up immediately without partial
    // data.
    std::stop_source cancelledSource{};
    cancelledSource.request_stop();
    LocalSurfaceFlowPatch cancelledPatch{};
    cancelledPatch.tileKey = tileKey;
    initializeLocalSurfaceFlowPatch(cancelledPatch, **wetSnapshot, tileCenter, baseClock, nullptr, 0U, false, false);
    std::map<std::uint32_t, AuthoritativeFlowColumnData> cancelledColumns;
    if (populateNeighborhoodBaseOverlay(cancelledPatch, **wetSnapshot, cancelledColumns, nullptr, &workerQueue,
                                        cancelledSource.get_token()) ||
        !cancelledPatch.neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
        std::fprintf(stderr, "[FAIL] CatchUpWorkerCancellation: pre-cancelled base overlay did not abort cleanly\n");
        return false;
    }
    if (buildAndCatchUpSurfaceFlowDomainPrivately(**wetSnapshot, tileKey, std::nullopt, 5.0,
                                                  cancelledSource.get_token(), &workerQueue)
            .has_value()) {
        std::fprintf(stderr, "[FAIL] CatchUpWorkerCancellation: pre-cancelled domain catch-up succeeded\n");
        return false;
    }

    // 2. Uncancelled private domain catch-up remains bitwise identical between 1T and 4T WorkQueue execution.
    const auto serialCatchUp =
        buildAndCatchUpSurfaceFlowDomainPrivately(**wetSnapshot, tileKey, std::nullopt, 0.20, {}, nullptr);
    const auto parallelCatchUp =
        buildAndCatchUpSurfaceFlowDomainPrivately(**wetSnapshot, tileKey, std::nullopt, 0.20, {}, &workerQueue);
    bool catchUpDeterministic = serialCatchUp.has_value() && parallelCatchUp.has_value() &&
                                serialCatchUp->tiles.size() == parallelCatchUp->tiles.size();
    for (std::size_t tileIndex = 0U; catchUpDeterministic && tileIndex < serialCatchUp->tiles.size(); ++tileIndex) {
        const auto& serialTile = serialCatchUp->tiles[tileIndex];
        const auto& parallelTile = parallelCatchUp->tiles[tileIndex];
        catchUpDeterministic = serialTile.tileKey == parallelTile.tileKey &&
                               serialTile.completedCanonicalSubsteps == parallelTile.completedCanonicalSubsteps &&
                               serialTile.state.cells.size() == parallelTile.state.cells.size() &&
                               serialTile.state.edgeUnitDischargesSquareMetersPerSecond ==
                                   parallelTile.state.edgeUnitDischargesSquareMetersPerSecond;
        for (std::size_t cellIndex = 0U; catchUpDeterministic && cellIndex < serialTile.state.cells.size();
             ++cellIndex) {
            catchUpDeterministic = serialTile.state.cells[cellIndex].mobileDepthMeters ==
                                   parallelTile.state.cells[cellIndex].mobileDepthMeters;
        }
    }
    if (!catchUpDeterministic) {
        std::fprintf(stderr, "[FAIL] CatchUpWorkerCancellation: 1T vs 4T domain catch-up diverged\n");
        return false;
    }

    // 3. Destroying an active SurfaceFlowTileCatchUpWorker mid-catch-up aborts cooperatively in < 200 ms.
    auto activeWorker = std::make_unique<SurfaceFlowTileCatchUpWorker>();
    activeWorker->requestCatchUp(*wetSnapshot, tileKey, std::nullopt, 600.0, false);
    std::this_thread::sleep_for(std::chrono::milliseconds(5));
    const auto destroyStart = std::chrono::steady_clock::now();
    activeWorker.reset();
    const double destroyMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - destroyStart).count();
    if (!(destroyMilliseconds < 200.0)) {
        std::fprintf(stderr, "[FAIL] CatchUpWorkerCancellation: active worker destroy took %.2f ms (limit 200 ms)\n",
                     destroyMilliseconds);
        return false;
    }

    // 4. MultiscaleLandformReliefInputs::mesoscaleFilterWidthMeters defaults to -1.0 (inheriting filterWidthMeters),
    //    and enableMesoscaleStratifiedRefinement == false guarantees zero 16 m mesoscale solves on orbital globe tiles.
    Configuration sandboxConfiguration{};
    sandboxConfiguration.seed = 597U;
    sandboxConfiguration.surfaceRefinements = 2U;
    sandboxConfiguration.stepCount = 10U;
    sandboxConfiguration.targetStep = 10U;
    sandboxConfiguration.initializationMode = PlanetInitializationMode::SandboxShowcase;
    auto sandboxSnapshot = PlanetModel::initialize(sandboxConfiguration, 2U, {}, workerQueue);
    const auto reliefData = sandboxSnapshot && *sandboxSnapshot
                                ? acquireAuthoritativeCrustalReliefData(**sandboxSnapshot, &workerQueue)
                                : nullptr;
    if (!reliefData || !reliefData->relief.grid || !reliefData->relief.processFields.regionalLandscapeCache) {
        std::fprintf(stderr, "[FAIL] MultiscaleFilterContract: missing regionalLandscapeCache on Sandbox snapshot\n");
        return false;
    }
    const auto& relief = reliefData->relief;
    const auto& regionalCache = *relief.processFields.regionalLandscapeCache;
    const auto islandLocation =
        world::voronoiSphere::locateDelaunayBarycentric(*relief.grid, core::Vector3Double{1.0, 0.0, 0.0});
    const auto evaluateAtFilterWidth = [&](double filterWidthMeters, bool enableMesoscale) {
        double elevationMeters = 800.0;
        return applyMultiscaleLandformRelief(
            MultiscaleLandformReliefInputs{
                .processFields = &relief.processFields,
                .cellPlasticDamages = relief.cellPlasticDamages,
                .cellLiquidMassFractions = relief.cellLiquidMassFractions,
                .hydrosphere = &relief.hydrosphere,
                .hasAuthoritativeSurfaceWater = relief.hasAuthoritativeSurfaceWater,
                .vertexCellIndices = islandLocation.vertexCellIndices,
                .barycentricWeights = islandLocation.barycentricWeights,
                .surfaceDirectionUnit = {1.0, 0.0, 0.0},
                .planetRadiusMeters = relief.referenceRadiusMeters,
                .planetSeed = relief.planetSeed,
                .surfaceTemperatureKelvin = 290.0,
                .cellDirections = std::span<const core::Vector3Double>(relief.grid->cellDirections),
                .filterWidthMeters = filterWidthMeters,
                .enableMesoscaleStratifiedRefinement = enableMesoscale,
            },
            elevationMeters);
    };
    const std::uint64_t initialMisses = regionalCache.mesoscaleStatistics().cacheMisses;
    const auto coarseInherited = evaluateAtFilterWidth(500.0, true);
    const std::uint64_t afterCoarseMisses = regionalCache.mesoscaleStatistics().cacheMisses;
    const auto fineOrbitalDisabled = evaluateAtFilterWidth(20.0, false);
    const std::uint64_t afterDisabledMisses = regionalCache.mesoscaleStatistics().cacheMisses;
    const auto fineSurfaceEnabled = evaluateAtFilterWidth(0.0, true);
    const std::uint64_t afterFineMisses = regionalCache.mesoscaleStatistics().cacheMisses;
    if (coarseInherited.mesoscaleStratified.applied || afterCoarseMisses != initialMisses ||
        fineOrbitalDisabled.mesoscaleStratified.applied || afterDisabledMisses != initialMisses ||
        !fineSurfaceEnabled.mesoscaleStratified.applied || !(afterFineMisses > initialMisses)) {
        std::fprintf(stderr, "[FAIL] MultiscaleFilterContract: mesoscale gating failed (%llu->%llu->%llu->%llu)\n",
                     static_cast<unsigned long long>(initialMisses), static_cast<unsigned long long>(afterCoarseMisses),
                     static_cast<unsigned long long>(afterDisabledMisses),
                     static_cast<unsigned long long>(afterFineMisses));
        return false;
    }
    std::printf(
        "[surface-session-cancellation] workerDestroy=%.2f ms 1T==4T=PASS mesoscaleMisses=%llu->%llu->%llu->%llu "
        "PASS\n",
        destroyMilliseconds, static_cast<unsigned long long>(initialMisses),
        static_cast<unsigned long long>(afterCoarseMisses), static_cast<unsigned long long>(afterDisabledMisses),
        static_cast<unsigned long long>(afterFineMisses));
    return true;
}

} // namespace derivean::engine::test::detail
