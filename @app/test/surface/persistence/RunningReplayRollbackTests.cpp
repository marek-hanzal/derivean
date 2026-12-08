// The running Path B fixture compares both live planet evolution and surface replay after a cancelled batch (342 lines).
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

bool verifyRunningReplayRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // Branch 4 (#107 review P2 running-simulation trackSubmittedFence(nullptr) rollback):
    // Execute an unpaused Path B replay with live 1/60 s simulation steps (including a 2-step
    // multi-step command buffer on submittedFrame 3), cancelling a single-step mid-replay batch,
    // a 2-step multi-step batch, and the checkpoint-reaching batch, then verify bit-exact parity
    // against a clean running Path B across planet epoch, all 40,962 planet cells, all 4 surface
    // domains, and boundary ledger.
    constexpr double liveReplayStepDeltaSeconds = 1.0 / 60.0;
    auto runFrameStepsForSubmittedIndex = [](int submittedFrameIndex) noexcept -> int {
        return (submittedFrameIndex == 3) ? 2 : 1;
    };

    render::simulation::GpuSimulationEngine cleanRunningEngine;
    engine::world::SimulationWorldState cleanRunningWorld{};
    std::vector<engine::gpu::GpuSurfaceCellState> cleanRunningDepartedSurface;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanRunningDepartedLedger{};
    if (!prepareEvictedPathBReturn(
            graphicsDevice, cleanRunningEngine, cleanRunningWorld, cleanRunningDepartedSurface, cleanRunningDepartedLedger
        )) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 running rollback): clean setup failed.\n");
        cleanRunningEngine.shutdown();
        return false;
    }
    int cleanRunningSubmittedFrames = 0;
    while (cleanRunningEngine.isSurfaceTransitionInProgress() && cleanRunningSubmittedFrames < 120) {
        cleanRunningEngine.preparePendingSurfaceTransition(cleanRunningWorld);
        if (!cleanRunningEngine.isSurfaceTransitionInProgress()) {
            break;
        }
        const int stepCountThisFrame = runFrameStepsForSubmittedIndex(cleanRunningSubmittedFrames);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int stepIndex = 0; stepIndex < stepCountThisFrame; ++stepIndex) {
            cleanRunningWorld.elapsedSimulationSeconds += liveReplayStepDeltaSeconds;
            cleanRunningWorld.completedSimulationSteps += 1ULL;
            cleanRunningEngine.dispatchFrameSimulation(
                commandBuffer,
                cleanRunningWorld,
                liveReplayStepDeltaSeconds,
                cleanRunningWorld.cameraState.surfacePositionMeters,
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
        }
        SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        cleanRunningEngine.trackSubmittedFence(frameFence, false, &cleanRunningWorld);
        ++cleanRunningSubmittedFrames;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    std::vector<engine::gpu::GpuPlanetCellState> cleanRunningGpuPlanetStates;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanRunningGpuMantleStates;
    std::vector<engine::gpu::GpuSurfaceCellState> cleanRunningSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanRunningBoundaryLedger{};
    const bool cleanRunningSynced =
        !cleanRunningEngine.isSurfaceTransitionInProgress() &&
        cleanRunningWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        cleanRunningEngine.syncCurrentPlanetStateBlocking(cleanRunningWorld) &&
        cleanRunningEngine.downloadActivePlanetAndMantleStates(
            cleanRunningGpuPlanetStates, cleanRunningGpuMantleStates
        ) &&
        cleanRunningEngine.downloadActiveSurfaceStates(cleanRunningSurfaceStates) &&
        cleanRunningEngine.downloadSurfaceBoundaryLedger(cleanRunningBoundaryLedger);
    cleanRunningEngine.shutdown();
    if (!cleanRunningSynced) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 running rollback): clean running Path B did not complete.\n");
        return false;
    }

    render::simulation::GpuSimulationEngine cancelledRunningEngine;
    engine::world::SimulationWorldState cancelledRunningWorld{};
    std::vector<engine::gpu::GpuSurfaceCellState> cancelledRunningDepartedSurface;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cancelledRunningDepartedLedger{};
    if (!prepareEvictedPathBReturn(
            graphicsDevice, cancelledRunningEngine,
            cancelledRunningWorld,
            cancelledRunningDepartedSurface,
            cancelledRunningDepartedLedger
        )) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 running rollback): fault setup failed.\n");
        cancelledRunningEngine.shutdown();
        return false;
    }
    bool cancelledSingleStepBatch = false;
    bool cancelledMultiStepBatch = false;
    bool cancelledRunningCheckpointBatch = false;
    int cancelledRunningSubmittedFrames = 0;
    int totalRunningAttempts = 0;
    while (cancelledRunningEngine.isSurfaceTransitionInProgress() && totalRunningAttempts < 140) {
        cancelledRunningEngine.preparePendingSurfaceTransition(cancelledRunningWorld);
        if (!cancelledRunningEngine.isSurfaceTransitionInProgress()) {
            break;
        }
        const SDL_GPUBuffer* preBatchPlanetBuffer = cancelledRunningEngine.activePlanetCellStateBuffer();
        const SDL_GPUBuffer* preBatchSurfaceBuffer = cancelledRunningEngine.activeSurfaceCellStateBuffer();
        const glm::vec4 preBatchRemainderEast = cancelledRunningEngine.domainShiftRemainderEastMeters();
        const glm::vec4 preBatchRemainderNorth = cancelledRunningEngine.domainShiftRemainderNorthMeters();
        const double preBatchElapsedSeconds = cancelledRunningWorld.elapsedSimulationSeconds;
        const std::uint64_t preBatchCompletedSteps = cancelledRunningWorld.completedSimulationSteps;

        const int stepCountThisFrame = runFrameStepsForSubmittedIndex(cancelledRunningSubmittedFrames);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int stepIndex = 0; stepIndex < stepCountThisFrame; ++stepIndex) {
            cancelledRunningWorld.elapsedSimulationSeconds += liveReplayStepDeltaSeconds;
            cancelledRunningWorld.completedSimulationSteps += 1ULL;
            cancelledRunningEngine.dispatchFrameSimulation(
                commandBuffer,
                cancelledRunningWorld,
                liveReplayStepDeltaSeconds,
                cancelledRunningWorld.cameraState.surfacePositionMeters,
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
        }

        const bool shouldCancelSingleStep =
            (!cancelledSingleStepBatch && cancelledRunningSubmittedFrames == 2);
        const bool shouldCancelMultiStep =
            (!cancelledMultiStepBatch && cancelledRunningSubmittedFrames == 3);
        const bool shouldCancelCheckpoint =
            (!cancelledRunningCheckpointBatch &&
             cancelledSingleStepBatch &&
             cancelledMultiStepBatch &&
             cancelledRunningWorld.pendingSurfaceTransition.replayProgressFraction >= 0.989);
        if (shouldCancelSingleStep || shouldCancelMultiStep || shouldCancelCheckpoint) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            cancelledRunningEngine.trackSubmittedFence(nullptr, false, &cancelledRunningWorld);
            cancelledRunningEngine.preparePendingSurfaceTransition(cancelledRunningWorld);

            const bool hostClockRestored =
                (cancelledRunningWorld.completedSimulationSteps == preBatchCompletedSteps) &&
                (std::abs(cancelledRunningWorld.elapsedSimulationSeconds - preBatchElapsedSeconds) < 1.0e-12);
            const bool firstCancelExactThreeSteps =
                !shouldCancelSingleStep ||
                (cancelledRunningWorld.completedSimulationSteps == 3ULL &&
                 std::abs(cancelledRunningWorld.elapsedSimulationSeconds - 0.05) < 1.0e-12);
            const bool planetBufferRestored =
                cancelledRunningEngine.activePlanetCellStateBuffer() == preBatchPlanetBuffer;
            const bool surfaceBufferRestored =
                cancelledRunningEngine.activeSurfaceCellStateBuffer() == preBatchSurfaceBuffer;
            const bool remaindersRestored =
                cancelledRunningEngine.domainShiftRemainderEastMeters() == preBatchRemainderEast &&
                cancelledRunningEngine.domainShiftRemainderNorthMeters() == preBatchRemainderNorth;
            if (!hostClockRestored ||
                !firstCancelExactThreeSteps ||
                !planetBufferRestored ||
                !surfaceBufferRestored ||
                !remaindersRestored ||
                !cancelledRunningEngine.isSurfaceTransitionInProgress() ||
                cancelledRunningWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 review P2 running cancel frame=%d steps=%d): "
                    "hostClock=%d firstCancelThreeSteps=%d elapsed=%.6f/%.6f completedSteps=%llu/%llu "
                    "planetBuffer=%d surfaceBuffer=%d remainders=%d active=%d\n",
                    cancelledRunningSubmittedFrames,
                    stepCountThisFrame,
                    hostClockRestored ? 1 : 0,
                    firstCancelExactThreeSteps ? 1 : 0,
                    cancelledRunningWorld.elapsedSimulationSeconds,
                    preBatchElapsedSeconds,
                    static_cast<unsigned long long>(cancelledRunningWorld.completedSimulationSteps),
                    static_cast<unsigned long long>(preBatchCompletedSteps),
                    planetBufferRestored ? 1 : 0,
                    surfaceBufferRestored ? 1 : 0,
                    remaindersRestored ? 1 : 0,
                    cancelledRunningEngine.isSurfaceTransitionInProgress() ? 1 : 0
                );
                cancelledRunningEngine.shutdown();
                return false;
            }
            if (shouldCancelSingleStep) {
                cancelledSingleStepBatch = true;
            } else if (shouldCancelMultiStep) {
                cancelledMultiStepBatch = true;
            } else {
                cancelledRunningCheckpointBatch = true;
            }
            ++totalRunningAttempts;
            continue;
        }

        SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        cancelledRunningEngine.trackSubmittedFence(frameFence, false, &cancelledRunningWorld);
        ++cancelledRunningSubmittedFrames;
        ++totalRunningAttempts;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    std::vector<engine::gpu::GpuPlanetCellState> cancelledRunningGpuPlanetStates;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> cancelledRunningGpuMantleStates;
    std::vector<engine::gpu::GpuSurfaceCellState> cancelledRunningSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cancelledRunningBoundaryLedger{};
    const bool cancelledRunningSynced =
        cancelledSingleStepBatch &&
        cancelledMultiStepBatch &&
        cancelledRunningCheckpointBatch &&
        !cancelledRunningEngine.isSurfaceTransitionInProgress() &&
        cancelledRunningWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        cancelledRunningEngine.syncCurrentPlanetStateBlocking(cancelledRunningWorld) &&
        cancelledRunningEngine.downloadActivePlanetAndMantleStates(
            cancelledRunningGpuPlanetStates, cancelledRunningGpuMantleStates
        ) &&
        cancelledRunningEngine.downloadActiveSurfaceStates(cancelledRunningSurfaceStates) &&
        cancelledRunningEngine.downloadSurfaceBoundaryLedger(cancelledRunningBoundaryLedger);
    cancelledRunningEngine.shutdown();

    const auto& cleanPlanet = cleanRunningWorld.currentPlanetState;
    const auto& recoveredPlanet = cancelledRunningWorld.currentPlanetState;
    // 1 initial step + 23 single-step frames + 1 two-step frame (frame 3, sharing one 5-event replay
    // budget across both microsteps, #130) = 24 submitted frames and 26 completed steps (26/60 s).
    const bool hostClockMatchesExact =
        (cleanRunningWorld.completedSimulationSteps == cancelledRunningWorld.completedSimulationSteps) &&
        (cancelledRunningWorld.completedSimulationSteps == 26ULL) &&
        (std::abs(cleanRunningWorld.elapsedSimulationSeconds - cancelledRunningWorld.elapsedSimulationSeconds) < 1.0e-12) &&
        (std::abs(cancelledRunningWorld.elapsedSimulationSeconds - (26.0 / 60.0)) < 1.0e-12);
    const bool planetEpochMatches =
        (cleanRunningSubmittedFrames == cancelledRunningSubmittedFrames) &&
        (cleanPlanet.completedStepCount == recoveredPlanet.completedStepCount) &&
        (std::abs(cleanPlanet.elapsedTimeSeconds - recoveredPlanet.elapsedTimeSeconds) < 1.0e-12);
    const bool gpuPlanetAndMantleBuffersBitExact =
        (cleanRunningGpuPlanetStates.size() == cancelledRunningGpuPlanetStates.size()) &&
        (cleanRunningGpuMantleStates.size() == cancelledRunningGpuMantleStates.size()) &&
        !cleanRunningGpuPlanetStates.empty() &&
        !cleanRunningGpuMantleStates.empty() &&
        (std::memcmp(
             cleanRunningGpuPlanetStates.data(),
             cancelledRunningGpuPlanetStates.data(),
             cleanRunningGpuPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState)
         ) == 0) &&
        (std::memcmp(
             cleanRunningGpuMantleStates.data(),
             cancelledRunningGpuMantleStates.data(),
             cleanRunningGpuMantleStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
         ) == 0);
    const bool planetCellsMatchExact =
        gpuPlanetAndMantleBuffersBitExact &&
        (cleanPlanet.fluidDepthMeters == recoveredPlanet.fluidDepthMeters) &&
        (cleanPlanet.temperatureKelvin == recoveredPlanet.temperatureKelvin) &&
        (cleanPlanet.depthTemperatureProduct == recoveredPlanet.depthTemperatureProduct) &&
        (cleanPlanet.solidFraction == recoveredPlanet.solidFraction) &&
        (cleanPlanet.cellMaterialIdentifiers == recoveredPlanet.cellMaterialIdentifiers) &&
        (cleanPlanet.cumulativeRadiatedDepthTemperature == recoveredPlanet.cumulativeRadiatedDepthTemperature) &&
        (cleanPlanet.mantleTemperatureDeltaKelvin == recoveredPlanet.mantleTemperatureDeltaKelvin);

    if (!cancelledRunningSynced || !hostClockMatchesExact || !planetEpochMatches || !planetCellsMatchExact) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 review P2 running Path B parity): synced=%d single=%d multi=%d checkpoint=%d "
            "hostClock=%d hostSteps=%llu/%llu hostElapsed=%.6f/%.6f frames=%d/%d planetSteps=%llu/%llu "
            "planetElapsed=%.6f/%.6f planetAndMantleBitExact=%d D3events=%.0f/%.0f\n",
            cancelledRunningSynced ? 1 : 0,
            cancelledSingleStepBatch ? 1 : 0,
            cancelledMultiStepBatch ? 1 : 0,
            cancelledRunningCheckpointBatch ? 1 : 0,
            hostClockMatchesExact ? 1 : 0,
            static_cast<unsigned long long>(cancelledRunningWorld.completedSimulationSteps),
            static_cast<unsigned long long>(cleanRunningWorld.completedSimulationSteps),
            cancelledRunningWorld.elapsedSimulationSeconds,
            cleanRunningWorld.elapsedSimulationSeconds,
            cancelledRunningSubmittedFrames,
            cleanRunningSubmittedFrames,
            static_cast<unsigned long long>(recoveredPlanet.completedStepCount),
            static_cast<unsigned long long>(cleanPlanet.completedStepCount),
            recoveredPlanet.elapsedTimeSeconds,
            cleanPlanet.elapsedTimeSeconds,
            planetCellsMatchExact ? 1 : 0,
            cancelledRunningBoundaryLedger[3].accountingEventCount,
            cleanRunningBoundaryLedger[3].accountingEventCount
        );
        return false;
    }
    if (!verifyAllDomainsBitIdentical(
            "running cancelled-submission vs clean running Path B landing",
            cleanRunningSurfaceStates,
            cancelledRunningSurfaceStates,
            cleanRunningBoundaryLedger,
            cancelledRunningBoundaryLedger
        )) {
        return false;
    }
    std::printf(
        "[test-gpu] #107 review P2 running Path B rollback (1-step + 2-step + checkpoint cancel, zero manual clock overrides): "
        "frames=%d hostSteps=%llu hostElapsed=%.6fs planetSteps=%llu | planetAndMantleBitExact=1 surfaceBitExact=1 | "
        "D3 events=%.0f (clean=%.0f)\n",
        cancelledRunningSubmittedFrames,
        static_cast<unsigned long long>(cancelledRunningWorld.completedSimulationSteps),
        cancelledRunningWorld.elapsedSimulationSeconds,
        static_cast<unsigned long long>(recoveredPlanet.completedStepCount),
        cancelledRunningBoundaryLedger[3].accountingEventCount,
        cleanRunningBoundaryLedger[3].accountingEventCount
    );
    return true;
}

} // namespace derivean::application::test::surface::persistence
