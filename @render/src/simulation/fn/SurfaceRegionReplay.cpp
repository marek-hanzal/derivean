// Cohesive frame-budgeted surface replay, adaptive paused physics time-budgeting (#130), submission-committed departure boundary ledger restoration, and arrival probe finalization (476 lines).
#include "simulation/fn/SurfaceRegionReplay.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean::render::simulation {

namespace {

double computeReplayProgressFraction(const SurfaceRegionPersistenceState& persistence) noexcept {
    const auto& replay = persistence.replayState;
    const std::uint64_t totalEvents = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());
    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;
    if (allEventsReplayed && allDueShiftsReplayed) {
        return 0.99;
    }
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
    return std::clamp(static_cast<double>(completedWork) / static_cast<double>(totalWork), 0.0, 0.99);
}

std::uint64_t currentSteadyClockNanoseconds() noexcept {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now().time_since_epoch()
        ).count()
    );
}

} // namespace

void recordCompletedReplayFrameDuration(
    SurfaceRegionPersistenceState& persistence,
    double elapsedMilliseconds
) noexcept {
    auto& replay = persistence.replayState;
    if (replay.lastDispatchedPhysicsEventCount > 0U && elapsedMilliseconds > 0.05) {
        const double measuredMillisecondsPerEvent = std::clamp(
            elapsedMilliseconds / static_cast<double>(replay.lastDispatchedPhysicsEventCount),
            0.25,
            25.0
        );
        persistence.smoothedMillisecondsPerPhysicsEvent =
            0.65 * persistence.smoothedMillisecondsPerPhysicsEvent + 0.35 * measuredMillisecondsPerEvent;
    }
    replay.lastDispatchedPhysicsEventCount = 0U;
    replay.lastDispatchedSteadyClockNanoseconds = 0ULL;
    replay.lastReplaySubmissionWasAsynchronous = false;
}

void commitPendingReplaySubmission(SurfaceRegionPersistenceState& persistence) noexcept {
    persistence.replayState.pendingSubmissionSnapshot = ReplaySubmissionRollbackSnapshot{};
}

void rollbackPendingReplaySubmission(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* worldState
) noexcept {
    auto& replay = persistence.replayState;
    replay.lastDispatchedPhysicsEventCount = 0U;
    replay.lastDispatchedSteadyClockNanoseconds = 0ULL;
    replay.lastReplaySubmissionWasAsynchronous = false;
    const ReplaySubmissionRollbackSnapshot& snapshot = replay.pendingSubmissionSnapshot;
    if (!snapshot.isValid) {
        return;
    }
    replay.deferReplayWorkThisFrame = snapshot.deferReplayWorkThisFrame;
    replay.awaitingArrivalProbe = snapshot.awaitingArrivalProbe;
    replay.replayEventCursor = snapshot.replayEventCursor;
    replay.shiftHistoryCursor = snapshot.shiftHistoryCursor;
    replay.replayAnchor = snapshot.replayAnchor;
    replay.hasDepartureBoundaryLedger = snapshot.hasDepartureBoundaryLedger;
    resources.activeSurfaceBufferIndex = snapshot.activeSurfaceBufferIndex;
    resources.domainShiftRemainderEastMeters = snapshot.domainShiftRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = snapshot.domainShiftRemainderNorthMeters;
    if (worldState != nullptr) {
        worldState->pendingSurfaceTransition.isReplayInProgress = snapshot.isReplayInProgress;
        worldState->pendingSurfaceTransition.replayProgressFraction = snapshot.replayProgressFraction;
        worldState->activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
    replay.pendingSubmissionSnapshot = ReplaySubmissionRollbackSnapshot{};
}

bool completePendingArrivalProbeIfReady(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept {
    auto& replay = persistence.replayState;
    if (!replay.isActive) {
        return false;
    }
    if (replay.pendingSubmissionSnapshot.isValid) {
        // Never finalize arrival while the command buffer carrying replay work or departure ledger
        // restoration has not yet been committed with a non-null GPU fence (#107).
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction =
            replay.pendingSubmissionSnapshot.replayProgressFraction;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return false;
    }
    if (!replay.awaitingArrivalProbe) {
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = computeReplayProgressFraction(persistence);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return false;
    }
    const std::uint64_t totalEvents = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());
    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;
    if (!allEventsReplayed || !allDueShiftsReplayed || replay.hasDepartureBoundaryLedger) {
        replay.awaitingArrivalProbe = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = computeReplayProgressFraction(persistence);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return false;
    }
    if (!publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
        return false;
    }
    replay.isActive = false;
    replay.awaitingArrivalProbe = false;
    replay.pendingSubmissionSnapshot = ReplaySubmissionRollbackSnapshot{};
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
    std::uint32_t maximumReplayEvents,
    bool isPausedReplayFrame
) {
    auto& replay = persistence.replayState;
    if (!replay.isActive || commandBuffer == nullptr) {
        return;
    }
    if (replay.pendingSubmissionSnapshot.isValid &&
        replay.pendingSubmissionSnapshot.commandBuffer != commandBuffer) {
        // Refuse to encode a second replay batch on a new command buffer until the previous replay
        // command buffer is explicitly committed or rolled back (#107).
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction =
            replay.pendingSubmissionSnapshot.replayProgressFraction;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return;
    }
    if (replay.deferReplayWorkThisFrame) {
        replay.deferReplayWorkThisFrame = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return;
    }

    ReplaySubmissionRollbackSnapshot preRecordSnapshot{};
    if (!replay.pendingSubmissionSnapshot.isValid) {
        preRecordSnapshot.isValid = true;
        preRecordSnapshot.commandBuffer = commandBuffer;
        preRecordSnapshot.deferReplayWorkThisFrame = replay.deferReplayWorkThisFrame;
        preRecordSnapshot.awaitingArrivalProbe = replay.awaitingArrivalProbe;
        preRecordSnapshot.replayEventCursor = replay.replayEventCursor;
        preRecordSnapshot.shiftHistoryCursor = replay.shiftHistoryCursor;
        preRecordSnapshot.replayAnchor = replay.replayAnchor;
        preRecordSnapshot.hasDepartureBoundaryLedger = replay.hasDepartureBoundaryLedger;
        preRecordSnapshot.activeSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
        preRecordSnapshot.domainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
        preRecordSnapshot.domainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
        preRecordSnapshot.isReplayInProgress = worldState.pendingSurfaceTransition.isReplayInProgress;
        preRecordSnapshot.replayProgressFraction = worldState.pendingSurfaceTransition.replayProgressFraction;
    }

    const std::uint64_t totalEvents = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());
    // Adaptive paused physics budget (#130): heavy surface physics steps (~2.2-2.5 ms each on D3D12)
    // are budgeted against a tight GPU time target (leaving > 25 ms headroom below 30 ms for Windows
    // WDDM preemption quanta and desktop UI), while lightweight shifts (~0.55 ms) retain full
    // maximumReplayEvents and live unpaused replay (stepDeltaSeconds > 0) retains full maximumReplayEvents
    // so catch-up strictly outpaces incoming steps.
    std::uint32_t maximumPhysicsEventsThisCall = maximumReplayEvents;
    if (isPausedReplayFrame && maximumReplayEvents > 1U) {
        const double targetPausedGpuMilliseconds =
            persistence.pendingAsyncCacheCapture.isActive ? 3.2 : 4.2;
        const double estimatedMillisecondsPerEvent =
            std::max(persistence.smoothedMillisecondsPerPhysicsEvent, 0.25);
        const std::uint32_t adaptiveBudget = static_cast<std::uint32_t>(
            std::floor(targetPausedGpuMilliseconds / estimatedMillisecondsPerEvent)
        );
        maximumPhysicsEventsThisCall = std::clamp(adaptiveBudget, 1U, maximumReplayEvents);
    }

    std::uint32_t executedThisCall = 0U;
    std::uint32_t executedPhysicsEventsThisCall = 0U;
    bool recordedReplayGpuWork = false;
    const std::uint64_t dispatchStartNanoseconds = currentSteadyClockNanoseconds();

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
        recordedReplayGpuWork = true;
        return true;
    };

    if (restoreDepartureLedgerIfReached()) {
        // Budget recorded surface shifts alongside simulation events (#74) so arbitrarily long same-epoch
        // shift histories (evicted sites or queued redirects) never drain unboundedly inside one frame.
        // Every replayed event uses replay.replayAnchor rather than worldState.surfaceAnchor (#81).
        while (executedThisCall < maximumReplayEvents) {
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
                const SurfaceAnchorInteriorColumn* targetInteriorColumnPointer =
                    recordedShift.updatesInteriorColumn ? &recordedShift.targetInteriorColumn : nullptr;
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
                        &replayCrustRelief,
                        targetInteriorColumnPointer
                    )) {
                    resources.domainShiftRemainderEastMeters = savedDomainShiftRemainderEastMeters;
                    resources.domainShiftRemainderNorthMeters = savedDomainShiftRemainderNorthMeters;
                    break;
                }
                replay.replayAnchor = recordedShift.targetAnchor;
                ++replay.shiftHistoryCursor;
                ++executedThisCall;
                recordedReplayGpuWork = true;
                if (!restoreDepartureLedgerIfReached()) {
                    break;
                }
                continue;
            }

            if (replay.replayEventCursor < totalEvents) {
                const CommittedSimulationEvent& event =
                    persistence.committedSimulationEvents[static_cast<std::size_t>(replay.replayEventCursor)];
                if (!event.isRadiativeCoolingEvent && executedPhysicsEventsThisCall >= maximumPhysicsEventsThisCall) {
                    break;
                }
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
                    ++executedPhysicsEventsThisCall;
                }
                ++replay.replayEventCursor;
                ++executedThisCall;
                recordedReplayGpuWork = true;
                if (!restoreDepartureLedgerIfReached()) {
                    break;
                }
                continue;
            }

            break;
        }
    }

    if (executedPhysicsEventsThisCall > 0U) {
        replay.lastDispatchedPhysicsEventCount = executedPhysicsEventsThisCall;
        replay.lastDispatchedSteadyClockNanoseconds = dispatchStartNanoseconds;
        replay.lastReplaySubmissionWasAsynchronous = false;
    } else {
        replay.lastDispatchedPhysicsEventCount = 0U;
        replay.lastDispatchedSteadyClockNanoseconds = 0ULL;
        replay.lastReplaySubmissionWasAsynchronous = false;
    }

    if (recordedReplayGpuWork && !replay.pendingSubmissionSnapshot.isValid) {
        replay.pendingSubmissionSnapshot = preRecordSnapshot;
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
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = computeReplayProgressFraction(persistence);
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
            persistence.replayState = PendingSurfaceReplayState{};
            persistence.replayState.isActive = true;
            persistence.replayState.replayEventCursor = executedStepCount;
            persistence.replayState.replayStartEventIndex = executedStepCount;
            persistence.replayState.replayAnchor = initialReplayAnchor;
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
            persistence.replayState = PendingSurfaceReplayState{};
            persistence.replayState.isActive = true;
            persistence.replayState.awaitingArrivalProbe = true;
            persistence.replayState.replayEventCursor = executedStepCount;
            persistence.replayState.replayStartEventIndex = executedStepCount;
            persistence.replayState.replayAnchor = initialReplayAnchor;
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        }
        return;
    }

    persistence.replayState = PendingSurfaceReplayState{};
    persistence.replayState.isActive = true;
    persistence.replayState.replayEventCursor = replayStartEvent;
    persistence.replayState.replayStartEventIndex = replayStartEvent;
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
            persistence.replayStepBudgetPerFrame,
            false
        );
        SDL_GPUFence* submissionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
        if (submissionFence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &submissionFence, 1U);
            SDL_ReleaseGPUFence(resources.gpuDevice, submissionFence);
            commitPendingReplaySubmission(persistence);
            completePendingArrivalProbeIfReady(resources, persistence, worldState);
        } else {
            rollbackPendingReplaySubmission(resources, persistence, &worldState);
        }
    }
}

} // namespace derivean::render::simulation
