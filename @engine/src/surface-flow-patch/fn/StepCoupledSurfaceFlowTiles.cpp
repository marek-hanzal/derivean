#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainOperators.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepConnectedCoupledDomainTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue) {
    if (auto assembled = assembleCoupledSurfaceFlowDomain(store, coupledTiles, startClock); !assembled) {
        return std::unexpected(std::move(assembled.error()));
    }

    int substepCount = 1;
    double substepSeconds = deltaSeconds;
    computeLocalSurfaceFlowSubstepSchedule(deltaSeconds, substepCount, substepSeconds);

    const auto& layout = store.cachedCoupledDomainLayout;
    const auto& graph = store.cachedCoupledDomainGraph;
    auto& coupledState = store.coupledStateBuffer;
    auto& coupledSkinTemperatures = store.coupledSkinTemperaturesBuffer;
    const auto& baseConfiguration = coupledTiles.front()->solverConfiguration;
    const bool useCoupledRadiativeSkin = baseConfiguration.enableThermalEvolution;
    simulation::surfaceFlow::SurfaceFlowConfiguration hydrodynamicConfiguration = baseConfiguration;
    if (useCoupledRadiativeSkin) {
        hydrodynamicConfiguration.enableThermalEvolution = false;
        hydrodynamicConfiguration.enablePhaseExchange = false;
    }

    const std::size_t tileCount = coupledTiles.size();
    const bool isCanonicalSubstep = substepSeconds == defaultLocalFlowMaximumSubstepSeconds;
    std::uint64_t runningCanonicalSubstep = coupledTiles.front()->completedCanonicalSubsteps;
    double runningElapsedSeconds = coupledTiles.front()->localElapsedSeconds;
    simulation::time::SimulationClock stepClock = startClock;

    const std::size_t maximumHistoryRecords = store.maximumSeamHistoryRecordsPerSeam;
    const int historyStartSubstep = maximumHistoryRecords == 0U
                                        ? substepCount
                                        : std::max(0, substepCount - static_cast<int>(maximumHistoryRecords));
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> domainSubstepLedgers;
    domainSubstepLedgers.reserve(static_cast<std::size_t>(substepCount));
    std::vector<std::vector<simulation::surfaceFlow::SurfaceFlowLedger>> perTileSubstepLedgers(tileCount);
    std::vector<std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords(
        static_cast<std::size_t>(substepCount - historyStartSubstep));
    std::vector<TileVolumeTotals> initialTileTotals;
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> currentTileLedgers;

    for (int substep = 0; substep < substepCount; ++substep) {
        runningCanonicalSubstep += isCanonicalSubstep ? 1U : 0U;
        runningElapsedSeconds =
            isCanonicalSubstep ? (static_cast<double>(runningCanonicalSubstep) * defaultLocalFlowMaximumSubstepSeconds)
                               : (runningElapsedSeconds + substepSeconds);
        stepClock = simulation::time::advanceSimulationClock(stepClock, substepSeconds);
        const LocalAstronomicalTidalForcing forcing =
            evaluateLocalAstronomicalTidalForcing(*coupledTiles.front(), stepClock);
        advanceCoupledDomainMomentumPreStep(coupledTiles, layout, graph, coupledState, forcing, substepSeconds,
                                            store.coupledMomentumScratchDischarges, workQueue);
        applyCoupledDomainAstronomicalForcing(coupledTiles, layout, graph, coupledState, forcing, workQueue);
        captureCoupledDomainThermalSkinSnapshot(graph, coupledState, coupledSkinTemperatures, layout, baseConfiguration,
                                                store.coupledThermalSkinSnapshot, initialTileTotals, workQueue);

        auto hydrodynamicLedger = simulation::surfaceFlow::evolveSurfaceFlow(
            graph, coupledState, substepSeconds, hydrodynamicConfiguration, store.sharedWorkspace, {}, workQueue);
        if (!hydrodynamicLedger) {
            return std::unexpected(std::move(hydrodynamicLedger.error()));
        }

        std::vector<SurfaceFlowSeamFluxRecord>* recordTarget =
            substep >= historyStartSubstep
                ? &substepSeamRecords[static_cast<std::size_t>(substep - historyStartSubstep)]
                : nullptr;
        advanceCoupledDomainRadiativeSkinAndLedgers(
            coupledTiles, layout, graph, coupledState, coupledSkinTemperatures, store.coupledThermalSkinSnapshot,
            initialTileTotals, store.sharedWorkspace, substepSeconds, runningCanonicalSubstep, useCoupledRadiativeSkin,
            hydrodynamicLedger->linearSolverIterations, workQueue, currentTileLedgers, recordTarget);

        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            perTileSubstepLedgers[tileIndex].push_back(currentTileLedgers[tileIndex]);
        }
        domainSubstepLedgers.push_back(
            aggregateSpatialTileLedgers(currentTileLedgers, hydrodynamicLedger->linearSolverIterations));
    }

    simulation::surfaceFlow::SurfaceFlowLedger aggregatedDomainLedger =
        simulation::surfaceFlow::combineSurfaceFlowLedgers(domainSubstepLedgers);
    if (!std::isfinite(aggregatedDomainLedger.relativeVolumeConservationError) ||
        aggregatedDomainLedger.relativeVolumeConservationError >
            baseConfiguration.volumeConservationRelativeTolerance) {
        return std::unexpected(
            std::format("Coupled surface-flow domain violated volume conservation (relativeError {:.3e} > {:.3e})",
                        aggregatedDomainLedger.relativeVolumeConservationError,
                        baseConfiguration.volumeConservationRelativeTolerance));
    }

    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        auto& tile = *coupledTiles[tileIndex];
        const auto cellOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.cellsPerTile);
        const auto edgeOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.internalEdgesPerTile);
        std::copy_n(coupledState.cells.begin() + cellOffset, layout.cellsPerTile, tile.state.cells.begin());
        std::copy_n(coupledState.edgeUnitDischargesSquareMetersPerSecond.begin() + edgeOffset,
                    layout.internalEdgesPerTile, tile.state.edgeUnitDischargesSquareMetersPerSecond.begin());
        tile.cellSkinTemperaturesKelvin.assign(coupledSkinTemperatures.begin() + cellOffset,
                                               coupledSkinTemperatures.begin() + cellOffset +
                                                   static_cast<std::ptrdiff_t>(layout.cellsPerTile));
        tile.completedCanonicalSubsteps = runningCanonicalSubstep;
        tile.localElapsedSeconds = runningElapsedSeconds;
        tile.lastSimulationClock = stepClock;
        for (const auto& substepTileLedger : perTileSubstepLedgers[tileIndex]) {
            simulation::surfaceFlow::appendSurfaceFlowLedger(tile.cumulativeLedger, substepTileLedger);
        }
    }
    recordCoupledSeamFluxHistory(store, layout, substepSeamRecords);
    return aggregatedDomainLedger;
}

} // namespace

std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(PersistentSurfaceFlowStore& store,
                                                                        LocalSurfaceFlowPatch& activePatch) {
    std::vector<LocalSurfaceFlowPatch*> group;
    if (!activePatch.hasActiveMobileFlow || !activePatch.usesCubeFaceLattice || !activePatch.sharedGraph) {
        group.push_back(&activePatch);
        return group;
    }

    const auto domainKeys = resolveCanonicalDomainTileKeys(activePatch.tileKey, activePatch.planetRadiusMeters);
    group.reserve(domainKeys.size());
    for (const auto& memberKey : domainKeys) {
        const auto iterator = store.tiles.find(memberKey);
        if (iterator == store.tiles.end()) {
            continue;
        }
        auto& candidate = iterator->second.patch;
        if (!candidate.hasActiveMobileFlow || !candidate.usesCubeFaceLattice || !candidate.sharedGraph ||
            candidate.gridSideCells != activePatch.gridSideCells ||
            candidate.completedCanonicalSubsteps != activePatch.completedCanonicalSubsteps ||
            std::abs(candidate.localElapsedSeconds - activePatch.localElapsedSeconds) > 1.0e-9) {
            continue;
        }
        group.push_back(&candidate);
    }
    if (group.empty()) {
        group.push_back(&activePatch);
    }
    std::ranges::sort(group, [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
        return first->tileKey < second->tileKey;
    });
    return group;
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepCoupledSurfaceFlowTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue) {
    if (coupledTiles.empty() || !std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }
    if (coupledTiles.size() == 1U) {
        return stepLocalSurfaceFlowPatch(*coupledTiles.front(), startClock, deltaSeconds, &store.sharedWorkspace,
                                         workQueue, &store.sharedRollbackState, 0U, false);
    }
    const auto components = partitionPermeableConnectedComponents(coupledTiles);
    if (components.size() == 1U) {
        return stepConnectedCoupledDomainTiles(store, components.front(), startClock, deltaSeconds, workQueue);
    }
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> componentLedgers;
    componentLedgers.reserve(components.size());
    std::uint32_t totalIterations = 0U;
    for (const auto& component : components) {
        auto stepped =
            component.size() == 1U
                ? stepLocalSurfaceFlowPatch(*component.front(), startClock, deltaSeconds, &store.sharedWorkspace,
                                            workQueue, &store.sharedRollbackState, 0U, false)
                : stepConnectedCoupledDomainTiles(store, component, startClock, deltaSeconds, workQueue);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        totalIterations += stepped->linearSolverIterations;
        componentLedgers.push_back(*stepped);
    }
    auto combined = aggregateSpatialTileLedgers(componentLedgers, totalIterations);
    combined.substepCount = componentLedgers.front().substepCount;
    return combined;
}

} // namespace derivean::engine::surfaceFlowPatch
