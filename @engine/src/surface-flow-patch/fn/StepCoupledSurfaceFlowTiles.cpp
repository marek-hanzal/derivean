// Cohesive coupled surface-flow domain stepper (288 lines): orchestrates multi-tile substep scheduling, arena-staged
// seam flux collection/validation, and H06 atomic commit across permeable connected components.
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainOperators.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowBreakingFoam.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/CommitCoupledSurfaceFlowStep.hpp"
#include "surface-flow-patch/fn/CommitSeamFluxHistoryBatch.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/schema/ArenaStagedSeamFluxBatch.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] bool isSinglePermeableConnectedComponent(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                                       frameArena::LinearBumpArena& scratchArena) {
    const std::size_t tileCount = coupledTiles.size();
    if (tileCount <= 1U) {
        return true;
    }
    const frameArena::ScopedFrameArenaCheckpoint checkpoint{scratchArena};
    auto visited = frameArena::makeFilledArenaVector<std::uint8_t>(scratchArena, tileCount, 0U);
    auto queue = frameArena::makeArenaVector<std::size_t>(scratchArena, tileCount);
    visited[0U] = 1U;
    queue.push_back(0U);
    for (std::size_t cursor = 0U; cursor < queue.size(); ++cursor) {
        const std::size_t currentIndex = queue[cursor];
        for (std::size_t candidateIndex = 0U; candidateIndex < tileCount; ++candidateIndex) {
            if (visited[candidateIndex] == 0U &&
                tilesSharePermeableWetSeam(*coupledTiles[currentIndex], *coupledTiles[candidateIndex])) {
                visited[candidateIndex] = 1U;
                queue.push_back(candidateIndex);
            }
        }
    }
    return queue.size() == tileCount;
}

[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepConnectedCoupledDomainTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue,
    const std::stop_token& cancellation, double astronomicalClockScale) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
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
    const auto& baseConfiguration = coupledTiles.front()->solverConfiguration;
    const bool useCoupledRadiativeSkin = baseConfiguration.enableThermalEvolution;
    simulation::surfaceFlow::SurfaceFlowConfiguration hydrodynamicConfiguration = baseConfiguration;
    if (useCoupledRadiativeSkin) {
        hydrodynamicConfiguration.enableThermalEvolution = false;
        hydrodynamicConfiguration.enablePhaseExchange = false;
    }

    const std::size_t tileCount = coupledTiles.size();
    const auto substepCountUnsigned = static_cast<std::size_t>(substepCount);
    const bool isCanonicalSubstep = substepSeconds == defaultLocalFlowMaximumSubstepSeconds;
    std::uint64_t runningCanonicalSubstep = coupledTiles.front()->completedCanonicalSubsteps;
    double runningElapsedSeconds = coupledTiles.front()->localElapsedSeconds;
    simulation::time::SimulationClock stepClock = startClock;

    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto domainSubstepLedgers =
        frameArena::makeArenaVector<simulation::surfaceFlow::SurfaceFlowLedger>(scratchArena, substepCountUnsigned);
    auto perTileSubstepLedgersFlat = frameArena::makeFilledArenaVector<simulation::surfaceFlow::SurfaceFlowLedger>(
        scratchArena, tileCount * substepCountUnsigned);
    ArenaStagedSeamFluxBatch coupledSeamBatch{scratchArena};
    ArenaStagedSeamFluxBatch deferredOuterSeamBatch{scratchArena};
    if (isCanonicalSubstep) {
        coupledSeamBatch.entries.reserve(substepCountUnsigned * layout.seamBindings.size());
        coupledSeamBatch.payloadDoubles.reserve(substepCountUnsigned * layout.seamBindings.size() * 4U *
                                                layout.gridSideCells);
    }
    auto initialTileTotals = frameArena::makeFilledArenaVector<TileVolumeTotals>(scratchArena, tileCount);
    auto postInjectionTotalsScratch = frameArena::makeFilledArenaVector<TileVolumeTotals>(scratchArena, tileCount);
    auto tileConsumedDeferredBorderMasks = frameArena::makeFilledArenaVector<std::uint8_t>(scratchArena, tileCount, 0U);
    auto tileDeferredBoundaryVolumes = frameArena::makeFilledArenaVector<double>(scratchArena, tileCount, 0.0);
    auto tileReceivedExternalInputSubstep =
        frameArena::makeFilledArenaVector<std::uint8_t>(scratchArena, tileCount, 0U);
    auto tileReceivedExternalInputCumulative =
        frameArena::makeFilledArenaVector<std::uint8_t>(scratchArena, tileCount, 0U);
    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t> stagedPhysicalApplySubsteps;
    auto currentTileLedgers =
        frameArena::makeFilledArenaVector<simulation::surfaceFlow::SurfaceFlowLedger>(scratchArena, tileCount);

    const double safeAstronomicalClockScale =
        (std::isfinite(astronomicalClockScale) && astronomicalClockScale > 0.0) ? astronomicalClockScale : 1.0;
    for (int substep = 0; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        runningCanonicalSubstep += isCanonicalSubstep ? 1U : 0U;
        runningElapsedSeconds =
            isCanonicalSubstep ? (static_cast<double>(runningCanonicalSubstep) * defaultLocalFlowMaximumSubstepSeconds)
                               : (runningElapsedSeconds + substepSeconds);
        stepClock = simulation::time::advanceSimulationClock(stepClock, substepSeconds * safeAstronomicalClockScale);
        const LocalAstronomicalTidalForcing forcing =
            evaluateLocalAstronomicalTidalForcing(*coupledTiles.front(), stepClock);
        advanceCoupledDomainMomentumPreStep(coupledTiles, layout, graph, coupledState, forcing, substepSeconds,
                                            store.coupledMomentumScratchDischarges, workQueue);
        captureCoupledDomainThermalSkinSnapshot(graph, coupledState, coupledSkinTemperatures, layout, baseConfiguration,
                                                store.coupledThermalSkinSnapshot, initialTileTotals, workQueue);
        if (isCanonicalSubstep) {
            if (auto appliedDeferred = applyCommittedDeferredOuterSeamFluxesForSubstep(
                    store, coupledTiles, layout, graph, coupledState, coupledSkinTemperatures, runningCanonicalSubstep,
                    tileConsumedDeferredBorderMasks, tileDeferredBoundaryVolumes, &stagedPhysicalApplySubsteps,
                    tileReceivedExternalInputSubstep);
                !appliedDeferred) {
                return std::unexpected(std::move(appliedDeferred.error()));
            }
            for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
                tileReceivedExternalInputCumulative[tileIndex] |= tileReceivedExternalInputSubstep[tileIndex];
            }
        } else {
            std::ranges::fill(tileConsumedDeferredBorderMasks, static_cast<std::uint8_t>(0U));
            std::ranges::fill(tileDeferredBoundaryVolumes, 0.0);
        }
        const bool anyConsumedDeferredBorder =
            std::ranges::any_of(tileConsumedDeferredBorderMasks, [](std::uint8_t mask) noexcept {
                return mask != 0U;
            });
        if (anyConsumedDeferredBorder) {
            captureCoupledDomainThermalSkinSnapshot(graph, coupledState, coupledSkinTemperatures, layout,
                                                    baseConfiguration, store.coupledThermalSkinSnapshot,
                                                    postInjectionTotalsScratch, workQueue);
        }
        applyCoupledDomainAstronomicalForcing(coupledTiles, layout, graph, coupledState, forcing,
                                              tileConsumedDeferredBorderMasks, workQueue, runningElapsedSeconds);

        auto hydrodynamicLedger =
            simulation::surfaceFlow::evolveSurfaceFlow(graph, coupledState, substepSeconds, hydrodynamicConfiguration,
                                                       store.sharedWorkspace, cancellation, workQueue);
        if (!hydrodynamicLedger) {
            return std::unexpected(std::move(hydrodynamicLedger.error()));
        }

        advanceCoupledDomainRadiativeSkinAndLedgers(
            coupledTiles, layout, graph, coupledState, coupledSkinTemperatures, store.coupledThermalSkinSnapshot,
            initialTileTotals, tileDeferredBoundaryVolumes, store.sharedWorkspace, substepSeconds,
            runningElapsedSeconds, runningCanonicalSubstep, useCoupledRadiativeSkin,
            hydrodynamicLedger->linearSolverIterations, workQueue, currentTileLedgers,
            isCanonicalSubstep ? &coupledSeamBatch : nullptr);
        if (coupledTiles.front()->fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
            advanceCoupledDomainBreakingFoam(coupledTiles, layout, coupledState, substepSeconds,
                                             store.coupledBreakingFoamBuffer, store.coupledBreakingFoamScratchBuffer,
                                             workQueue);
        }
        if (isCanonicalSubstep) {
            collectOutgoingDeferredOuterSeamFluxesForSubstep(store, coupledTiles, layout,
                                                             store.coupledThermalSkinSnapshot, store.sharedWorkspace,
                                                             tileConsumedDeferredBorderMasks, runningCanonicalSubstep,
                                                             useCoupledRadiativeSkin, deferredOuterSeamBatch);
        }

        const auto substepIndex = static_cast<std::size_t>(substep);
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            perTileSubstepLedgersFlat[tileIndex * substepCountUnsigned + substepIndex] = currentTileLedgers[tileIndex];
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

    // Validate ALL coupled seam-history and deferred outer-seam appends BEFORE mutating any tile,
    // completedCanonicalSubsteps, physical apply watermark, or seam discharge (H06 atomic validate-before-mutate).
    if (auto validated = validateArenaStagedSeamFluxBatches(store, coupledSeamBatch, deferredOuterSeamBatch);
        !validated) {
        return std::unexpected(std::move(validated.error()));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }

    commitCoupledSurfaceFlowStepToStore(store, coupledTiles, layout, runningCanonicalSubstep, runningElapsedSeconds,
                                        stepClock, tileReceivedExternalInputCumulative, perTileSubstepLedgersFlat,
                                        substepCountUnsigned, stagedPhysicalApplySubsteps, coupledSeamBatch,
                                        deferredOuterSeamBatch, workQueue);
    return aggregatedDomainLedger;
}

} // namespace

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepCoupledSurfaceFlowTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue,
    bool externalInputsAlreadyChecked, std::stop_token cancellation, double astronomicalClockScale) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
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
                                         &store.sharedWorkspace, workQueue, &store.sharedRollbackState, 0U, false,
                                         cancellation, astronomicalClockScale);
    }
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    if (isSinglePermeableConnectedComponent(coupledTiles, scratchArena)) {
        const frameArena::ScopedFrameArenaCheckpoint sortCheckpoint{scratchArena};
        auto sortedTiles = frameArena::makeArenaVector<LocalSurfaceFlowPatch*>(scratchArena, coupledTiles.size());
        sortedTiles.assign(coupledTiles.begin(), coupledTiles.end());
        std::ranges::sort(sortedTiles,
                          [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
                              return first->tileKey < second->tileKey;
                          });
        return stepConnectedCoupledDomainTiles(store, sortedTiles, canonicalStartClock, deltaSeconds, workQueue,
                                               cancellation, astronomicalClockScale);
    }
    const auto components = partitionPermeableConnectedComponents(coupledTiles);
    store.coupledStateBufferResident = false;
    const frameArena::ScopedFrameArenaCheckpoint ledgerCheckpoint{scratchArena};
    auto componentLedgers =
        frameArena::makeArenaVector<simulation::surfaceFlow::SurfaceFlowLedger>(scratchArena, components.size());
    std::uint32_t totalIterations = 0U;
    for (const auto& component : components) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        auto stepped = component.size() == 1U
                           ? stepLocalSurfaceFlowPatch(*component.front(), canonicalStartClock, deltaSeconds,
                                                       &store.sharedWorkspace, workQueue, &store.sharedRollbackState,
                                                       0U, false, cancellation, astronomicalClockScale)
                           : stepConnectedCoupledDomainTiles(store, component, canonicalStartClock, deltaSeconds,
                                                             workQueue, cancellation, astronomicalClockScale);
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
