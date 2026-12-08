// The paused Path B fixture compares a clean landing with repeated mid-replay and checkpoint cancellation (342 lines).
#include "surface/persistence/DepartureLedgerScenarios.hpp"

#include "surface/persistence/DepartureLedgerFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::persistence {

// Branch 3 (#107 P2 production GpuSimulationEngine trackSubmittedFence(nullptr) rollback):
// Seed 42, 1 live Metal step, pause, 240 frames @ 25 km/s flight, LRU eviction, Path B return through
// the production GpuSimulationEngine facade. Cancel both a mid-replay shift batch (verifying surface
// buffer index and remainder rollback) and the checkpoint-reaching departure-ledger batch via
// SDL_CancelGPUCommandBuffer + trackSubmittedFence(nullptr, false), verify landing stays deferred in
// OrbitalGlobe, then retry with real fences and verify bit-exact parity against a clean Path B landing.
bool verifyPausedReplayRollback(const render::device::GraphicsDevice& graphicsDevice) {
    render::simulation::GpuSimulationEngine cleanEngine;
    engine::world::SimulationWorldState cleanWorld{};
    std::vector<engine::gpu::GpuSurfaceCellState> cleanDepartedSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanDepartedBoundaryLedger{};
    if (!prepareEvictedPathBReturn(
            graphicsDevice, cleanEngine, cleanWorld, cleanDepartedSurfaceStates, cleanDepartedBoundaryLedger
        )) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 engine rollback): clean Path B setup failed.\n");
        cleanEngine.shutdown();
        return false;
    }
    int cleanReplayFrames = 0;
    while (cleanEngine.isSurfaceTransitionInProgress() && cleanReplayFrames < 100) {
        cleanEngine.preparePendingSurfaceTransition(cleanWorld);
        if (!cleanEngine.isSurfaceTransitionInProgress()) {
            break;
        }
        SDL_GPUCommandBuffer* replayCommandBuffer =
            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        cleanEngine.dispatchFrameSimulation(
            replayCommandBuffer,
            cleanWorld,
            0.0,
            cleanWorld.cameraState.surfacePositionMeters,
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_GPUFence* replayFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
        cleanEngine.trackSubmittedFence(replayFence, false);
        cleanReplayFrames += 1;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    cleanEngine.pollCompletedReadbacks(cleanWorld, true);
    const std::size_t cleanRemainingRetiredFences = cleanEngine.pendingRetiredSubmissionFenceCount();
    std::vector<engine::gpu::GpuSurfaceCellState> cleanLandedSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanLandedBoundaryLedger{};
    const bool cleanDownloaded =
        cleanRemainingRetiredFences == 0U &&
        !cleanEngine.isSurfaceTransitionInProgress() &&
        cleanWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        cleanEngine.downloadActiveSurfaceStates(cleanLandedSurfaceStates) &&
        cleanEngine.downloadSurfaceBoundaryLedger(cleanLandedBoundaryLedger);
    cleanEngine.shutdown();
    if (!cleanDownloaded ||
        cleanLandedBoundaryLedger[3].accountingEventCount != 242.0f ||
        readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(cleanLandedBoundaryLedger[3]) >= -1.0f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 P2 engine rollback): clean Path B landing did not complete cleanly (downloaded=%d retiredFences=%zu D3 events=%.0f rad=%.3f).\n",
            cleanDownloaded ? 1 : 0,
            cleanRemainingRetiredFences,
            cleanLandedBoundaryLedger[3].accountingEventCount,
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(cleanLandedBoundaryLedger[3])
        );
        return false;
    }
    if (!verifyAllDomainsBitIdentical(
            "clean Path B landing vs departed surface",
            cleanDepartedSurfaceStates,
            cleanLandedSurfaceStates,
            cleanDepartedBoundaryLedger,
            cleanLandedBoundaryLedger
        )) {
        return false;
    }

    // Execute multiple independent cancelled-submission Path B recovery runs with escalating
    // mid-replay and repeated checkpoint cancellations so rapid async fence submission/retirement
    // is verified bit-identically across all 4 domains (events, volume, enthalpy, radiative sum) (#107).
    struct CancelledPathBSchedule {
        int requiredMidReplayCancels = 1;
        int requiredCheckpointCancels = 1;
        std::array<int, 3> midReplayCancelAttempts{-1, -1, -1};
    };
    constexpr std::array<CancelledPathBSchedule, 3> cancelledPathBSchedules = {{
        {1, 1, {2, -1, -1}},
        {2, 2, {1, 5, -1}},
        {3, 2, {0, 4, 9}},
    }};

    int lastRecoveredReplayFrames = 0;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        lastRecoveredBoundaryLedger{};
    for (std::size_t iterationIndex = 0U; iterationIndex < cancelledPathBSchedules.size(); ++iterationIndex) {
        const CancelledPathBSchedule& schedule = cancelledPathBSchedules[iterationIndex];
        render::simulation::GpuSimulationEngine cancelledSubmissionEngine;
        engine::world::SimulationWorldState cancelledSubmissionWorld{};
        std::vector<engine::gpu::GpuSurfaceCellState> cancelledDepartedSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            cancelledDepartedBoundaryLedger{};
        if (!prepareEvictedPathBReturn(
                graphicsDevice,
                cancelledSubmissionEngine,
                cancelledSubmissionWorld,
                cancelledDepartedSurfaceStates,
                cancelledDepartedBoundaryLedger
            )) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 engine rollback iter=%zu): fault-injected Path B setup failed.\n",
                iterationIndex
            );
            cancelledSubmissionEngine.shutdown();
            return false;
        }

        int completedMidReplayCancels = 0;
        int completedCheckpointCancels = 0;
        int recoveredReplayFrames = 0;
        while (cancelledSubmissionEngine.isSurfaceTransitionInProgress() && recoveredReplayFrames < 140) {
            cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);
            if (!cancelledSubmissionEngine.isSurfaceTransitionInProgress()) {
                break;
            }
            const SDL_GPUBuffer* preBatchSurfaceBuffer = cancelledSubmissionEngine.activeSurfaceCellStateBuffer();
            const glm::vec4 preBatchRemainderEastMeters = cancelledSubmissionEngine.domainShiftRemainderEastMeters();
            const glm::vec4 preBatchRemainderNorthMeters = cancelledSubmissionEngine.domainShiftRemainderNorthMeters();

            SDL_GPUCommandBuffer* replayCommandBuffer =
                SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            cancelledSubmissionEngine.dispatchFrameSimulation(
                replayCommandBuffer,
                cancelledSubmissionWorld,
                0.0,
                cancelledSubmissionWorld.cameraState.surfacePositionMeters,
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );

            const bool shouldCancelMidReplay =
                completedMidReplayCancels < schedule.requiredMidReplayCancels &&
                recoveredReplayFrames == schedule.midReplayCancelAttempts[static_cast<std::size_t>(completedMidReplayCancels)];
            if (shouldCancelMidReplay) {
                SDL_CancelGPUCommandBuffer(replayCommandBuffer);
                cancelledSubmissionEngine.trackSubmittedFence(nullptr, false);
                cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);
                const bool surfaceBufferRestored =
                    cancelledSubmissionEngine.activeSurfaceCellStateBuffer() == preBatchSurfaceBuffer;
                const bool remaindersRestored =
                    cancelledSubmissionEngine.domainShiftRemainderEastMeters() == preBatchRemainderEastMeters &&
                    cancelledSubmissionEngine.domainShiftRemainderNorthMeters() == preBatchRemainderNorthMeters;
                if (!surfaceBufferRestored ||
                    !remaindersRestored ||
                    !cancelledSubmissionEngine.isSurfaceTransitionInProgress() ||
                    cancelledSubmissionWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#107 P2 engine mid-replay cancel iter=%zu): bufferRestored=%d remaindersRestored=%d active=%d view=%d\n",
                        iterationIndex,
                        surfaceBufferRestored ? 1 : 0,
                        remaindersRestored ? 1 : 0,
                        cancelledSubmissionEngine.isSurfaceTransitionInProgress() ? 1 : 0,
                        static_cast<int>(cancelledSubmissionWorld.activeViewMode)
                    );
                    cancelledSubmissionEngine.shutdown();
                    return false;
                }
                completedMidReplayCancels += 1;
                recoveredReplayFrames += 1;
                continue;
            }

            if (completedCheckpointCancels < schedule.requiredCheckpointCancels &&
                cancelledSubmissionWorld.pendingSurfaceTransition.replayProgressFraction >= 0.989) {
                // Verify arrival cannot finalize while the final batch is still unsubmitted.
                cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);
                const bool stayedDeferredBeforeCommit =
                    cancelledSubmissionEngine.isSurfaceTransitionInProgress() &&
                    cancelledSubmissionWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;

                // Cancel this exact checkpoint-reaching command buffer and report failed submission via trackSubmittedFence(nullptr).
                SDL_CancelGPUCommandBuffer(replayCommandBuffer);
                cancelledSubmissionEngine.trackSubmittedFence(nullptr, false);
                cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);

                const bool stayedDeferredAfterCancel =
                    cancelledSubmissionEngine.isSurfaceTransitionInProgress() &&
                    cancelledSubmissionWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe &&
                    cancelledSubmissionWorld.pendingSurfaceTransition.isReplayInProgress &&
                    cancelledSubmissionWorld.pendingSurfaceTransition.replayProgressFraction < 0.985 &&
                    cancelledSubmissionEngine.activeSurfaceCellStateBuffer() == preBatchSurfaceBuffer &&
                    cancelledSubmissionEngine.domainShiftRemainderEastMeters() == preBatchRemainderEastMeters &&
                    cancelledSubmissionEngine.domainShiftRemainderNorthMeters() == preBatchRemainderNorthMeters;
                if (!stayedDeferredBeforeCommit || !stayedDeferredAfterCancel) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#107 P2 engine checkpoint cancel iter=%zu): beforeCommit=%d afterCancel=%d active=%d view=%d progress=%.4f\n",
                        iterationIndex,
                        stayedDeferredBeforeCommit ? 1 : 0,
                        stayedDeferredAfterCancel ? 1 : 0,
                        cancelledSubmissionEngine.isSurfaceTransitionInProgress() ? 1 : 0,
                        static_cast<int>(cancelledSubmissionWorld.activeViewMode),
                        cancelledSubmissionWorld.pendingSurfaceTransition.replayProgressFraction
                    );
                    cancelledSubmissionEngine.shutdown();
                    return false;
                }
                completedCheckpointCancels += 1;
                recoveredReplayFrames += 1;
                continue;
            }

            SDL_GPUFence* replayFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
            cancelledSubmissionEngine.trackSubmittedFence(replayFence, false);
            recoveredReplayFrames += 1;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        cancelledSubmissionEngine.pollCompletedReadbacks(cancelledSubmissionWorld, true);
        const std::size_t remainingRetiredFences = cancelledSubmissionEngine.pendingRetiredSubmissionFenceCount();

        std::vector<engine::gpu::GpuSurfaceCellState> recoveredEngineSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            recoveredEngineBoundaryLedger{};
        const bool recoveredDownloaded =
            remainingRetiredFences == 0U &&
            completedMidReplayCancels == schedule.requiredMidReplayCancels &&
            completedCheckpointCancels == schedule.requiredCheckpointCancels &&
            !cancelledSubmissionEngine.isSurfaceTransitionInProgress() &&
            cancelledSubmissionWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            cancelledSubmissionEngine.downloadActiveSurfaceStates(recoveredEngineSurfaceStates) &&
            cancelledSubmissionEngine.downloadSurfaceBoundaryLedger(recoveredEngineBoundaryLedger);
        cancelledSubmissionEngine.shutdown();

        bool allDomainLedgersPopulated = true;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            if (recoveredEngineBoundaryLedger[domainIndex].accountingEventCount !=
                cleanLandedBoundaryLedger[domainIndex].accountingEventCount ||
                recoveredEngineBoundaryLedger[domainIndex].accountingEventCount <= 0.0f) {
                allDomainLedgersPopulated = false;
            }
        }

        if (!recoveredDownloaded ||
            !allDomainLedgersPopulated ||
            recoveredEngineBoundaryLedger[3].accountingEventCount != 242.0f ||
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredEngineBoundaryLedger[3]) >= -1.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 engine cancelled-submission recovery iter=%zu): downloaded=%d retiredFences=%zu midCancel=%d/%d checkpointCancel=%d/%d D0..D3 events=%.0f/%.0f/%.0f/%.0f D3(H=%.6e, rad=%.3f)\n",
                iterationIndex,
                recoveredDownloaded ? 1 : 0,
                remainingRetiredFences,
                completedMidReplayCancels,
                schedule.requiredMidReplayCancels,
                completedCheckpointCancels,
                schedule.requiredCheckpointCancels,
                recoveredEngineBoundaryLedger[0].accountingEventCount,
                recoveredEngineBoundaryLedger[1].accountingEventCount,
                recoveredEngineBoundaryLedger[2].accountingEventCount,
                recoveredEngineBoundaryLedger[3].accountingEventCount,
                readSurfaceBoundaryEnthalpyKelvinCubicMeters(recoveredEngineBoundaryLedger[3]),
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredEngineBoundaryLedger[3])
            );
            return false;
        }
        if (!verifyAllDomainsBitIdentical(
                "engine cancelled-submission vs clean Path B landing",
                cleanLandedSurfaceStates,
                recoveredEngineSurfaceStates,
                cleanLandedBoundaryLedger,
                recoveredEngineBoundaryLedger
            ) ||
            !verifyAllDomainsBitIdentical(
                "engine cancelled-submission vs departed surface",
                cancelledDepartedSurfaceStates,
                recoveredEngineSurfaceStates,
                cancelledDepartedBoundaryLedger,
                recoveredEngineBoundaryLedger
            )) {
            return false;
        }
        lastRecoveredReplayFrames = recoveredReplayFrames;
        lastRecoveredBoundaryLedger = recoveredEngineBoundaryLedger;
    }
    std::printf(
        "[test-gpu] #107 P2 GpuSimulationEngine trackSubmittedFence(nullptr) rollback (3 iterations, up to 3 mid-cancels + 2 checkpoint-cancels): lastFrames=%d (clean=%d) | bitExactVsClean=1 | D0..D3 events=%.0f/%.0f/%.0f/%.0f (D3 H=%.6e, rad=%.3f)\n",
        lastRecoveredReplayFrames,
        cleanReplayFrames,
        lastRecoveredBoundaryLedger[0].accountingEventCount,
        lastRecoveredBoundaryLedger[1].accountingEventCount,
        lastRecoveredBoundaryLedger[2].accountingEventCount,
        lastRecoveredBoundaryLedger[3].accountingEventCount,
        readSurfaceBoundaryEnthalpyKelvinCubicMeters(lastRecoveredBoundaryLedger[3]),
        readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(lastRecoveredBoundaryLedger[3])
    );
    return true;
}

} // namespace derivean::application::test::surface::persistence
