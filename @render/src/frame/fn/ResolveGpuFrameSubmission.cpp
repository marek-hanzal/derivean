#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "horizon/fn/RecordHorizonSeamPatch.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "surface/fn/DispatchSurfaceProbe.hpp"
#include "replay/fn/CommitSurfaceReplayFrame.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include <utility>

namespace derivean::render::simulation {

void resolveGpuFrameSubmissionFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    ReplayFenceTimingObserver* replayTimingObserver,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState,
    bool observeOrbitalTimeJumpCompletion
) noexcept {
    const auto* failedSurfaceWriteCommandBuffer = std::exchange(resources.failedSurfaceWriteCommandBuffer, nullptr);
    if (submittedFence != nullptr && failedSurfaceWriteCommandBuffer != nullptr &&
        (failedSurfaceWriteCommandBuffer == persistence.pendingFrameSubmissionSnapshot.commandBuffer ||
         failedSurfaceWriteCommandBuffer == persistence.replayState.pendingSubmissionSnapshot.commandBuffer)) {
        // A fence covers GPU execution, including a partial recording that must roll back.
        enqueueOrReleaseRetiredSubmissionFence(resources, submittedFence);
        submittedFence = nullptr;
    }
    resources.activeRecordingCommandBuffer = nullptr;
    resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources.protectedPreRecordSurfaceBufferIndex = GpuSimulationResources::kSurfaceBufferSlotCount;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex =
        GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
    resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex =
        GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;
    persistence.pendingAsyncCacheCapture.harvestedSliceThisFrame = false;
    horizon::resolveHorizonSeamPatchSubmission(
        resources.probeHorizonSeamPatchCache, persistence.pendingFrameSubmissionSnapshot.commandBuffer, submittedFence != nullptr
    );
    const bool recordedProbeReadback = std::exchange(resources.lastDispatchedIncludedProbe, false);
    const auto recordedPlanetReadback = std::exchange(resources.recordedPlanetReadback, std::nullopt);
    if (submittedFence == nullptr) {
        const bool retryPlanetReadback =
            recordedPlanetReadback.has_value() || resources.deferredPlanetReadbackRequested;
        engine::world::SimulationWorldState* rollbackWorldState =
            (worldState != nullptr) ? worldState : persistence.pendingFrameSubmissionSnapshot.worldState;
        rollbackPendingReplaySubmission(resources, persistence, rollbackWorldState);
        rollbackPendingFrameSubmission(resources, persistence, rollbackWorldState);
        // The rejected copy's metadata is gone. Keep its request for a fresh copy from a later frame.
        resources.deferredPlanetReadbackRequested =
            resources.deferredPlanetReadbackRequested || retryPlanetReadback;
        retireCompletedSubmissionFences(resources, false);
        return;
    }
    const auto& frameSnapshot = persistence.pendingFrameSubmissionSnapshot;
    const bool recordedOrbitalJumpBatch = observeOrbitalTimeJumpCompletion &&
        resources.pendingOrbitalTimeJumpFence == nullptr && frameSnapshot.isValid &&
        frameSnapshot.worldState != nullptr &&
        frameSnapshot.worldOrbitalMacroEpoch != frameSnapshot.worldState->orbitalMacroEpoch;
    if (recordedOrbitalJumpBatch) {
        resources.pendingOrbitalTimeJumpFence = submittedFence;
    }
    commitPendingReplaySubmission(persistence);
    commitPendingFrameSubmission(resources, persistence);
    harvestCompletedReplayTimingSubmissions(resources, persistence, replayTimingObserver, false);
    bool fenceOwned = recordedOrbitalJumpBatch;
    if (resources.gpuDevice != nullptr && persistence.replayState.lastDispatchedPhysicsEventCount > 0U) {
        const std::uint32_t dispatchedPhysicsEvents = persistence.replayState.lastDispatchedPhysicsEventCount;
        const std::uint64_t dispatchStartNanoseconds = persistence.replayState.lastDispatchedSteadyClockNanoseconds;
        persistence.replayState.lastDispatchedPhysicsEventCount = 0U;
        persistence.replayState.lastDispatchedSteadyClockNanoseconds = 0ULL;
        // Only track GPU physics timing when the fence is still unsignaled upon registration so the
        // observer brackets the actual false->true completion transition. An already-signaled fence
        // (e.g., after a blocking swapchain Present in SDL3 D3D12_Submit or a caller wait before
        // trackSubmittedFence) has an unknown completion instant and includes host wait time (#130).
        if (replayTimingObserver != nullptr && !SDL_QueryGPUFence(resources.gpuDevice, submittedFence)) {
            if (replayTimingObserver->registerSubmissionFence(submittedFence)) {
                resources.pendingReplayTimingSubmissions.push_back(PendingReplayTimingSubmission{
                    submittedFence,
                    dispatchedPhysicsEvents,
                    dispatchStartNanoseconds,
                });
                fenceOwned = true;
            }
        }
    }
    if (recordedProbeReadback) {
        const std::uint32_t slot = resources.lastDispatchedProbeSlot;
        SDL_GPUFence* supersededProbeFence = resources.probeFences[slot];
        resources.probeFences[slot] = submittedFence;
        resources.probeSequences[slot] = resources.nextProbeSequence++;
        fenceOwned = true;
        if (supersededProbeFence != nullptr &&
            !isSubmissionFenceReferenced(resources, supersededProbeFence)) {
            enqueueOrReleaseRetiredSubmissionFence(resources, supersededProbeFence);
        }
    }

    // The last successful copy in this command buffer owns the metadata, even if a later step
    // recorded no copy. Allocate its generation at submit so a pre-record blocking read cannot
    // supersede bytes that will only become available after this fence.
    (void)includedPlanetDiagnosticsCopy;
    if (recordedPlanetReadback && resources.pendingPlanetReadbackFence == nullptr) {
        resources.pendingPlanetReadbackFence = submittedFence;
        resources.pendingPlanetReadback = *recordedPlanetReadback;
        resources.pendingPlanetReadback.generation = resources.nextPlanetReadbackGeneration++;
        fenceOwned = true;
    }

    retireCompletedSubmissionFences(resources, false);
    if (!fenceOwned) {
        enqueueOrReleaseRetiredSubmissionFence(resources, submittedFence);
    }
}

void trackSubmittedFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState
) noexcept {
    resolveGpuFrameSubmissionFence(
        resources,
        persistence,
        nullptr,
        submittedFence,
        includedPlanetDiagnosticsCopy,
        worldState
    );
}

} // namespace derivean::render::simulation
