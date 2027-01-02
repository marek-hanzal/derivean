#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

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
    const bool isCanonicalSubstep = substepSeconds == defaultLocalFlowMaximumSubstepSeconds;
    std::uint64_t runningCanonicalSubstep = coupledTiles.front()->completedCanonicalSubsteps;
    double runningElapsedSeconds = coupledTiles.front()->localElapsedSeconds;
    simulation::time::SimulationClock stepClock = startClock;

    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> domainSubstepLedgers;
    domainSubstepLedgers.reserve(static_cast<std::size_t>(substepCount));
    std::vector<std::vector<simulation::surfaceFlow::SurfaceFlowLedger>> perTileSubstepLedgers(tileCount);
    std::vector<std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords(
        isCanonicalSubstep ? static_cast<std::size_t>(substepCount) : 0U);
    std::vector<TileVolumeTotals> initialTileTotals;
    std::vector<TileVolumeTotals> postInjectionTotalsScratch;
    std::vector<std::uint8_t> tileConsumedDeferredBorderMasks;
    std::vector<double> tileDeferredBoundaryVolumes;
    std::vector<std::uint8_t> tileReceivedExternalInputSubstep;
    std::vector<std::uint8_t> tileReceivedExternalInputCumulative(tileCount, 0U);
    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t> stagedPhysicalApplySubsteps;
    std::vector<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingDeferredOuterRecords;
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> currentTileLedgers;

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
                    &tileReceivedExternalInputSubstep);
                !appliedDeferred) {
                return std::unexpected(std::move(appliedDeferred.error()));
            }
            for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
                tileReceivedExternalInputCumulative[tileIndex] |= tileReceivedExternalInputSubstep[tileIndex];
            }
        } else {
            tileConsumedDeferredBorderMasks.assign(tileCount, 0U);
            tileDeferredBoundaryVolumes.assign(tileCount, 0.0);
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

        std::vector<SurfaceFlowSeamFluxRecord>* recordTarget =
            isCanonicalSubstep ? &substepSeamRecords[static_cast<std::size_t>(substep)] : nullptr;
        advanceCoupledDomainRadiativeSkinAndLedgers(
            coupledTiles, layout, graph, coupledState, coupledSkinTemperatures, store.coupledThermalSkinSnapshot,
            initialTileTotals, tileDeferredBoundaryVolumes, store.sharedWorkspace, substepSeconds,
            runningElapsedSeconds, runningCanonicalSubstep, useCoupledRadiativeSkin,
            hydrodynamicLedger->linearSolverIterations, workQueue, currentTileLedgers, recordTarget);
        if (coupledTiles.front()->fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
            advanceCoupledDomainBreakingFoam(coupledTiles, layout, coupledState, substepSeconds,
                                             store.coupledBreakingFoamBuffer, store.coupledBreakingFoamScratchBuffer,
                                             workQueue);
        }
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

    // Validate and stage ALL coupled seam-history and deferred outer-seam appends BEFORE mutating any tile,
    // completedCanonicalSubsteps, physical apply watermark, or seam discharge (H06 atomic validate-before-mutate).
    StagedSeamFluxHistoryBatch stagedSeamHistories;
    if (auto stagedCoupled = stageCoupledSeamFluxRecords(store, layout, substepSeamRecords, stagedSeamHistories);
        !stagedCoupled) {
        return std::unexpected(std::move(stagedCoupled.error()));
    }
    if (auto stagedOuter = stageDeferredOuterSeamFluxRecords(store, pendingDeferredOuterRecords, stagedSeamHistories);
        !stagedOuter) {
        return std::unexpected(std::move(stagedOuter.error()));
    }

    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }

    commitCoupledSurfaceFlowStepToStore(store, coupledTiles, layout, runningCanonicalSubstep, runningElapsedSeconds,
                                        stepClock, tileReceivedExternalInputCumulative, perTileSubstepLedgers,
                                        stagedPhysicalApplySubsteps, stagedSeamHistories, pendingDeferredOuterRecords,
                                        workQueue);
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
    const auto components = partitionPermeableConnectedComponents(coupledTiles);
    if (components.size() == 1U) {
        return stepConnectedCoupledDomainTiles(store, components.front(), canonicalStartClock, deltaSeconds, workQueue,
                                               cancellation, astronomicalClockScale);
    }
    store.coupledStateBufferResident = false;
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> componentLedgers;
    componentLedgers.reserve(components.size());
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
