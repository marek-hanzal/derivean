// Cohesive coupled multi-tile surface-flow step orchestrator (~286 lines): manages resident coupled domain
// buffers, forcing, momentum pre-step, hydrodynamic solve, thermal skin, seam replay, and parallel commit.
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainOperators.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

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
    if (auto assembled = assembleCoupledSurfaceFlowDomain(store, coupledTiles, startClock, workQueue); !assembled) {
        return std::unexpected(std::move(assembled.error()));
    }
    // Invalidate residency before mutating coupledStateBuffer in-place so a rejected step cannot leave stale state.
    store.coupledStateBufferResident = false;

    int substepCount = 1;
    double substepSeconds = deltaSeconds;
    computeLocalSurfaceFlowSubstepSchedule(deltaSeconds, substepCount, substepSeconds);

    const auto& layout = store.cachedCoupledDomainLayout;
    const auto& graph = store.cachedCoupledDomainGraph;
    auto& coupledState = store.coupledStateBuffer;
    auto& coupledSkinTemperatures = store.coupledSkinTemperaturesBuffer;
    auto& coupledCrustThicknesses = store.coupledCrustThicknessesBuffer;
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
    std::vector<TileVolumeTotals> postInjectionTotalsScratch;
    std::vector<std::uint8_t> tileConsumedDeferredBorderMasks;
    std::vector<double> tileDeferredBoundaryVolumes;
    std::vector<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingDeferredOuterRecords;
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
        captureCoupledDomainThermalSkinSnapshot(graph, coupledState, coupledSkinTemperatures, coupledCrustThicknesses,
                                                layout, baseConfiguration, store.coupledThermalSkinSnapshot,
                                                initialTileTotals, workQueue);
        applyCommittedDeferredOuterSeamFluxesForSubstep(store, coupledTiles, layout, graph, coupledState,
                                                        coupledSkinTemperatures, runningCanonicalSubstep,
                                                        tileConsumedDeferredBorderMasks, tileDeferredBoundaryVolumes);
        const bool anyConsumedDeferredBorder =
            std::ranges::any_of(tileConsumedDeferredBorderMasks, [](std::uint8_t mask) noexcept {
                return mask != 0U;
            });
        if (anyConsumedDeferredBorder) {
            captureCoupledDomainThermalSkinSnapshot(
                graph, coupledState, coupledSkinTemperatures, coupledCrustThicknesses, layout, baseConfiguration,
                store.coupledThermalSkinSnapshot, postInjectionTotalsScratch, workQueue);
        }
        applyCoupledDomainAstronomicalForcing(coupledTiles, layout, graph, coupledState, forcing,
                                              tileConsumedDeferredBorderMasks, workQueue);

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
            coupledTiles, layout, graph, coupledState, coupledSkinTemperatures, coupledCrustThicknesses,
            store.coupledThermalSkinSnapshot, initialTileTotals, tileDeferredBoundaryVolumes, store.sharedWorkspace,
            substepSeconds, runningElapsedSeconds, runningCanonicalSubstep, useCoupledRadiativeSkin,
            hydrodynamicLedger->linearSolverIterations, workQueue, currentTileLedgers, recordTarget);
        if (isCanonicalSubstep) {
            collectOutgoingDeferredOuterSeamFluxesForSubstep(store, coupledTiles, layout,
                                                             store.coupledThermalSkinSnapshot, store.sharedWorkspace,
                                                             tileConsumedDeferredBorderMasks, runningCanonicalSubstep,
                                                             useCoupledRadiativeSkin, pendingDeferredOuterRecords);
        }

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

    const bool componentHasExternalInput =
        std::ranges::any_of(coupledTiles, [](const LocalSurfaceFlowPatch* tile) noexcept {
            return tile->hasExternalPhysicalInput;
        });
    const auto commitTile = [&](std::size_t tileIndex) noexcept {
        auto& tile = *coupledTiles[tileIndex];
        const auto cellOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.cellsPerTile);
        const auto edgeOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.internalEdgesPerTile);
        std::copy_n(coupledState.cells.begin() + cellOffset, layout.cellsPerTile, tile.state.cells.begin());
        std::copy_n(coupledState.edgeUnitDischargesSquareMetersPerSecond.begin() + edgeOffset,
                    layout.internalEdgesPerTile, tile.state.edgeUnitDischargesSquareMetersPerSecond.begin());
        if (tile.cellSkinTemperaturesKelvin.size() == layout.cellsPerTile) {
            std::copy_n(coupledSkinTemperatures.begin() + cellOffset, layout.cellsPerTile,
                        tile.cellSkinTemperaturesKelvin.begin());
        } else {
            tile.cellSkinTemperaturesKelvin.assign(coupledSkinTemperatures.begin() + cellOffset,
                                                   coupledSkinTemperatures.begin() + cellOffset +
                                                       static_cast<std::ptrdiff_t>(layout.cellsPerTile));
        }
        if (tile.cellCrustThicknessMeters.size() == layout.cellsPerTile) {
            std::copy_n(coupledCrustThicknesses.begin() + cellOffset, layout.cellsPerTile,
                        tile.cellCrustThicknessMeters.begin());
        } else {
            tile.cellCrustThicknessMeters.assign(coupledCrustThicknesses.begin() + cellOffset,
                                                 coupledCrustThicknesses.begin() + cellOffset +
                                                     static_cast<std::ptrdiff_t>(layout.cellsPerTile));
        }
        tile.completedCanonicalSubsteps = runningCanonicalSubstep;
        tile.localElapsedSeconds = runningElapsedSeconds;
        tile.lastSimulationClock = stepClock;
        tile.hasExternalPhysicalInput = tile.hasExternalPhysicalInput || componentHasExternalInput;
        for (const auto& substepTileLedger : perTileSubstepLedgers[tileIndex]) {
            simulation::surfaceFlow::appendSurfaceFlowLedger(tile.cumulativeLedger, substepTileLedger);
        }
        markCommittedTileStateDigest(tile);
    };
    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            commitTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, commitTile);
    }
    recordCoupledSeamFluxHistory(store, layout, substepSeamRecords);
    commitOutgoingDeferredOuterSeamFluxRecords(store, pendingDeferredOuterRecords);

    store.residentCoupledTilePointers.resize(tileCount);
    store.residentCoupledTileDigests.resize(tileCount);
    store.residentCoupledTileSubsteps.resize(tileCount);
    store.residentCoupledTileElapsedSeconds.resize(tileCount);
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto* tile = coupledTiles[tileIndex];
        store.residentCoupledTilePointers[tileIndex] = tile;
        store.residentCoupledTileDigests[tileIndex] = tile->lastCommittedStateDigest;
        store.residentCoupledTileSubsteps[tileIndex] = tile->completedCanonicalSubsteps;
        store.residentCoupledTileElapsedSeconds[tileIndex] = tile->localElapsedSeconds;
    }
    store.coupledStateBufferResident = true;
    return aggregatedDomainLedger;
}

} // namespace

std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(PersistentSurfaceFlowStore& store,
                                                                        LocalSurfaceFlowPatch& activePatch,
                                                                        core::WorkQueue* workQueue) {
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
    expandCoupledWavefrontGroup(store, group, workQueue);
    return group;
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepCoupledSurfaceFlowTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue,
    bool externalInputsAlreadyChecked) {
    if (coupledTiles.empty() || !std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }
    // Copy startClock by value so stepping component 0 cannot mutate an aliased tile.lastSimulationClock for
    // component 1.
    const simulation::time::SimulationClock canonicalStartClock = startClock;
    if (!externalInputsAlreadyChecked) {
        detectExternalPhysicalInputsInStore(store, workQueue);
    }
    if (coupledTiles.size() == 1U) {
        store.coupledStateBufferResident = false;
        return stepLocalSurfaceFlowPatch(*coupledTiles.front(), canonicalStartClock, deltaSeconds,
                                         &store.sharedWorkspace, workQueue, &store.sharedRollbackState, 0U, false);
    }
    const auto components = partitionPermeableConnectedComponents(coupledTiles);
    if (components.size() == 1U) {
        return stepConnectedCoupledDomainTiles(store, components.front(), canonicalStartClock, deltaSeconds, workQueue);
    }
    store.coupledStateBufferResident = false;
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> componentLedgers;
    componentLedgers.reserve(components.size());
    std::uint32_t totalIterations = 0U;
    for (const auto& component : components) {
        auto stepped =
            component.size() == 1U
                ? stepLocalSurfaceFlowPatch(*component.front(), canonicalStartClock, deltaSeconds,
                                            &store.sharedWorkspace, workQueue, &store.sharedRollbackState, 0U, false)
                : stepConnectedCoupledDomainTiles(store, component, canonicalStartClock, deltaSeconds, workQueue);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        totalIterations += stepped->linearSolverIterations;
        componentLedgers.push_back(*stepped);
    }
    store.coupledStateBufferResident = false;
    auto combined = aggregateSpatialTileLedgers(componentLedgers, totalIterations);
    combined.substepCount = componentLedgers.front().substepCount;
    return combined;
}

} // namespace derivean::engine::surfaceFlowPatch
