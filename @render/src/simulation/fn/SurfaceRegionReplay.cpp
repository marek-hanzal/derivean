// Cohesive frame-budgeted surface replay, departure boundary ledger restoration, and arrival probe finalization (320 lines).
#include "simulation/fn/SurfaceRegionReplay.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"

#include <algorithm>

namespace derivean::render::simulation {

bool completePendingArrivalProbeIfReady(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept {
    auto& replay = persistence.replayState;
    if (!replay.isActive || !replay.awaitingArrivalProbe) {
        return false;
    }
    const std::uint64_t totalEvents = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());
    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;
    if (!allEventsReplayed || !allDueShiftsReplayed || replay.hasDepartureBoundaryLedger) {
        replay.awaitingArrivalProbe = false;
        return false;
    }
    if (!publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
        return false;
    }
    replay.isActive = false;
    replay.awaitingArrivalProbe = false;
    worldState.pendingSurfaceTransition.isReplayInProgress = false;
    worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
    worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
    return true;
}

void advanceReplayBudgetOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maxReplayEvents
) {
    auto& replay = persistence.replayState;
    if (!replay.isActive || commandBuffer == nullptr) {
        return;
    }
    if (replay.deferReplayWorkThisFrame) {
        replay.deferReplayWorkThisFrame = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return;
    }

    const std::uint64_t totalEvents = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());
    std::uint32_t executedThisCall = 0U;

    auto restoreDepartureLedgerIfReached = [&]() noexcept -> bool {
        if (!replay.hasDepartureBoundaryLedger ||
            replay.replayEventCursor != replay.departureLedgerEventIndex ||
            replay.shiftHistoryCursor != replay.departureLedgerShiftCount) {
            return true;
        }
        const std::uint32_t departureLedgerByteCount =
            engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
        if (!uploadBufferWithinCommandBuffer(
                resources.gpuDevice,
                commandBuffer,
                resources.domainBoundaryLedgerBuffer,
                resources.ledgerUploadStagingBuffer,
                replay.departureBoundaryLedger.data(),
                departureLedgerByteCount,
                false
            )) {
            return false;
        }
        replay.hasDepartureBoundaryLedger = false;
        return true;
    };

    if (restoreDepartureLedgerIfReached()) {
        // Budget recorded surface shifts alongside simulation events (#74) so arbitrarily long same-epoch
        // shift histories (evicted sites or queued redirects) never drain unboundedly inside one frame.
        // Every replayed event uses replay.replayAnchor rather than worldState.surfaceAnchor (#81).
        while (executedThisCall < maxReplayEvents) {
            if (replay.shiftHistoryCursor < replay.replayShifts.size() &&
                replay.replayShifts[replay.shiftHistoryCursor].eventIndex <= replay.replayEventCursor) {
                const RecordedSurfaceShift& recordedShift = replay.replayShifts[replay.shiftHistoryCursor];
                const engine::gpu::GpuCrustReliefParams replayCrustRelief =
                    engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, recordedShift.targetAnchor);
                engine::gpu::SurfacePlanetSpatialPatch reconstructedPatch{};
                if (recordedShift.hasSpatialPatch) {
                    reconstructedPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
                        worldState.planetGrid,
                        worldState.planetConfiguration,
                        recordedShift.primaryFluidMaterial,
                        recordedShift.targetAnchor,
                        recordedShift.planetSnapshotEpoch,
                        persistence.recordedPlanetCellSnapshots
                    );
                }
                if (recordedShift.updatesInteriorColumn &&
                    !uploadSurfaceAnchorInteriorWithinCommandBuffer(
                        commandBuffer, resources, recordedShift.targetInteriorColumn
                    )) {
                    break;
                }
                const auto savedDomainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
                const auto savedDomainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
                if (!dispatchSurfaceShift(
                        commandBuffer,
                        resources,
                        recordedShift.deltaEastMeters,
                        recordedShift.deltaNorthMeters,
                        recordedShift.planetFallbackState,
                        recordedShift.planetFallbackSpecificEnthalpyEquivalentKelvin,
                        recordedShift.planetThermalColumnDepthMeters,
                        reconstructedPatch.hasSpatialSamples ? &reconstructedPatch : nullptr,
                        &replayCrustRelief
                    )) {
                    resources.domainShiftRemainderEastMeters = savedDomainShiftRemainderEastMeters;
                    resources.domainShiftRemainderNorthMeters = savedDomainShiftRemainderNorthMeters;
                    break;
                }
                replay.replayAnchor = recordedShift.targetAnchor;
                ++replay.shiftHistoryCursor;
                ++executedThisCall;
                if (!restoreDepartureLedgerIfReached()) {
                    break;
                }
                continue;
            }

            if (replay.replayEventCursor < totalEvents) {
                const CommittedSimulationEvent& event =
                    persistence.committedSimulationEvents[static_cast<std::size_t>(replay.replayEventCursor)];
                if (event.isRadiativeCoolingEvent) {
                    dispatchSurfaceRadiativeCoolingPass(
                        commandBuffer,
                        resources,
                        worldState,
                        replay.replayAnchor,
                        event.startElapsedSeconds,
                        event.deltaSeconds
                    );
                } else {
                    dispatchSurfacePhysicsSubsteps(
                        commandBuffer,
                        resources,
                        worldState,
                        replay.replayAnchor,
                        event.startElapsedSeconds,
                        event.deltaSeconds
                    );
                    if (worldState.planetConfiguration.enableRadiativeCoolingToSpace ||
                        worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat) {
                        dispatchSurfaceRadiativeCoolingPass(
                            commandBuffer,
                            resources,
                            worldState,
                            replay.replayAnchor,
                            event.startElapsedSeconds,
                            event.deltaSeconds
                        );
                    }
                }
                ++replay.replayEventCursor;
                ++executedThisCall;
                if (!restoreDepartureLedgerIfReached()) {
                    break;
                }
                continue;
            }

            break;
        }
    }

    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;

    if (allEventsReplayed && allDueShiftsReplayed && !replay.hasDepartureBoundaryLedger) {
        // Never publish a CPU height estimate on an open command buffer (#112): keep OrbitalGlobe active
        // until the final replay command buffer is submitted and the authoritative GPU SurfaceProbe completes.
        replay.awaitingArrivalProbe = true;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    } else {
        replay.awaitingArrivalProbe = false;
        const std::uint64_t totalEventWork =
            (totalEvents > replay.replayStartEventIndex) ? (totalEvents - replay.replayStartEventIndex) : 0ULL;
        const std::uint64_t completedEventWork =
            (replay.replayEventCursor > replay.replayStartEventIndex)
                ? (replay.replayEventCursor - replay.replayStartEventIndex)
                : 0ULL;
        const std::uint64_t totalWork =
            std::max<std::uint64_t>(1ULL, totalEventWork + static_cast<std::uint64_t>(replay.replayShifts.size()));
        const std::uint64_t completedWork =
            completedEventWork + static_cast<std::uint64_t>(replay.shiftHistoryCursor);
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction =
            (allEventsReplayed && allDueShiftsReplayed)
                ? 0.99
                : std::clamp(static_cast<double>(completedWork) / static_cast<double>(totalWork), 0.0, 0.99);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
}

void queueOrCompleteSurfaceReplay(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& initialReplayAnchor,
    std::uint64_t replayStartEvent,
    std::uint64_t executedStepCount,
    std::vector<RecordedSurfaceShift> shiftsToReplay,
    bool restoreDepartureBoundaryLedger
) {
    const bool applyDepartureLedger =
        restoreDepartureBoundaryLedger && persistence.activeRegionHistory.hasDepartureBoundaryLedger;
    const std::uint64_t remainingEvents =
        (executedStepCount > replayStartEvent) ? (executedStepCount - replayStartEvent) : 0ULL;
    const std::uint64_t totalWorkItems = remainingEvents + static_cast<std::uint64_t>(shiftsToReplay.size());
    if (totalWorkItems == 0ULL) {
        const bool isDepartureLedgerRestored =
            !applyDepartureLedger ||
            uploadSurfaceBoundaryLedgerBlocking(resources, persistence.activeRegionHistory.departureBoundaryLedger);
        if (!isDepartureLedgerRestored) {
            persistence.replayState.isActive = true;
            persistence.replayState.deferReplayWorkThisFrame = false;
            persistence.replayState.awaitingArrivalProbe = false;
            persistence.replayState.replayEventCursor = executedStepCount;
            persistence.replayState.replayStartEventIndex = executedStepCount;
            persistence.replayState.shiftHistoryCursor = 0U;
            persistence.replayState.replayAnchor = initialReplayAnchor;
            persistence.replayState.replayShifts.clear();
            persistence.replayState.hasDepartureBoundaryLedger = true;
            persistence.replayState.departureLedgerEventIndex = executedStepCount;
            persistence.replayState.departureLedgerShiftCount = 0U;
            persistence.replayState.departureBoundaryLedger =
                persistence.activeRegionHistory.departureBoundaryLedger;
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
            return;
        }
        if (publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
            worldState.pendingSurfaceTransition.isReplayInProgress = false;
            worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
            worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
        } else {
            persistence.replayState.isActive = true;
            persistence.replayState.deferReplayWorkThisFrame = false;
            persistence.replayState.awaitingArrivalProbe = true;
            persistence.replayState.replayEventCursor = executedStepCount;
            persistence.replayState.replayStartEventIndex = executedStepCount;
            persistence.replayState.shiftHistoryCursor = 0U;
            persistence.replayState.replayAnchor = initialReplayAnchor;
            persistence.replayState.replayShifts.clear();
            persistence.replayState.hasDepartureBoundaryLedger = false;
            persistence.replayState.departureLedgerEventIndex = 0ULL;
            persistence.replayState.departureLedgerShiftCount = 0U;
            persistence.replayState.departureBoundaryLedger = {};
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        }
        return;
    }

    persistence.replayState.isActive = true;
    persistence.replayState.deferReplayWorkThisFrame = false;
    persistence.replayState.awaitingArrivalProbe = false;
    persistence.replayState.replayEventCursor = replayStartEvent;
    persistence.replayState.replayStartEventIndex = replayStartEvent;
    persistence.replayState.shiftHistoryCursor = 0U;
    persistence.replayState.replayAnchor = initialReplayAnchor;
    persistence.replayState.replayShifts = std::move(shiftsToReplay);
    persistence.replayState.hasDepartureBoundaryLedger = applyDepartureLedger;
    persistence.replayState.departureLedgerEventIndex =
        applyDepartureLedger ? persistence.activeRegionHistory.departureLedgerEventIndex : 0ULL;
    persistence.replayState.departureLedgerShiftCount =
        applyDepartureLedger ? persistence.activeRegionHistory.departureLedgerShiftCount : 0U;
    persistence.replayState.departureBoundaryLedger =
        applyDepartureLedger
            ? persistence.activeRegionHistory.departureBoundaryLedger
            : std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>{};
    worldState.pendingSurfaceTransition.isReplayInProgress = true;
    worldState.pendingSurfaceTransition.replayProgressFraction = 0.0;
    worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;

    if (totalWorkItems <= static_cast<std::uint64_t>(persistence.replayStepBudgetPerFrame)) {
        SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (replayCommandBuffer == nullptr) {
            return;
        }
        advanceReplayBudgetOnCommandBuffer(
            replayCommandBuffer,
            resources,
            persistence,
            worldState,
            persistence.replayStepBudgetPerFrame
        );
        SDL_GPUFence* submissionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
        if (submissionFence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &submissionFence, 1U);
            SDL_ReleaseGPUFence(resources.gpuDevice, submissionFence);
            completePendingArrivalProbeIfReady(resources, persistence, worldState);
        }
    }
}

} // namespace derivean::render::simulation
