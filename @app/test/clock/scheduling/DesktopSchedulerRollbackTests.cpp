#include "clock/scheduling/DesktopSchedulerRollbackTests.hpp"

#include "surface/persistence/DepartureLedgerFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test::clock::scheduling {

bool verifyDesktopSchedulerRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // Branch 5 (#107 review P2 desktop beginFrameSubmission + micro-step scheduler rollback):
    // Verify that submission rollback keeps the elapsed time recorded before beginFrameSubmission.
    // Only the attempted debit, manual-step request, clocks, and GPU state roll back.
    render::simulation::GpuSimulationEngine cleanSchedulerEngine;
    engine::world::SimulationWorldState cleanSchedulerWorld = engine::world::createInitialSimulationWorld(42ULL);
    cleanSchedulerWorld.isSimulationPaused = false;
    engine::world::switchActiveViewMode(cleanSchedulerWorld, engine::camera::ViewMode::SurfaceVoxels);
    if (!cleanSchedulerEngine.initialize(graphicsDevice, cleanSchedulerWorld)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 scheduler rollback): clean initialize failed.\n");
        return false;
    }

    render::simulation::GpuSimulationEngine cancelledSchedulerEngine;
    engine::world::SimulationWorldState cancelledSchedulerWorld = engine::world::createInitialSimulationWorld(42ULL);
    cancelledSchedulerWorld.isSimulationPaused = false;
    engine::world::switchActiveViewMode(cancelledSchedulerWorld, engine::camera::ViewMode::SurfaceVoxels);
    if (!cancelledSchedulerEngine.initialize(graphicsDevice, cancelledSchedulerWorld)) {
        cleanSchedulerEngine.shutdown();
        std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 scheduler rollback): fault initialize failed.\n");
        return false;
    }

    auto runDesktopFrameSequence = [&](
        render::simulation::GpuSimulationEngine& simulationEngine,
        engine::world::SimulationWorldState& worldState,
        double frameDeltaSeconds,
        bool cancelSubmission
    ) -> bool {
        engine::world::accumulateLiveSimulationTime(worldState, frameDeltaSeconds);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        const bool simulationReady = simulationEngine.beginFrameSubmission(commandBuffer, worldState);
        const std::uint32_t fixedMicroStepCount = simulationReady
            ? engine::world::consumeDeterministicMicroStepCount(worldState)
            : 0U;
        if (fixedMicroStepCount == 0U) {
            simulationEngine.dispatchFrameSimulation(
                commandBuffer,
                worldState,
                0.0,
                worldState.cameraState.surfacePositionMeters,
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
        } else {
            for (std::uint32_t microStepIndex = 0U; microStepIndex < fixedMicroStepCount; ++microStepIndex) {
                engine::world::advanceWorldSimulationClock(worldState, engine::world::kCanonicalMicroStepSeconds);
                worldState.completedSimulationSteps += 1ULL;
                simulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    engine::world::kCanonicalMicroStepSeconds,
                    worldState.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }
        }
        if (cancelSubmission) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
            return true;
        }
        SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(frameFence, false, &worldState);
        return frameFence != nullptr;
    };

    // A stalled frame has enough time to run four steps and still leave a backlog.
    constexpr double stalledFrameSeconds = 0.25;
    const double expectedRetainedSeconds = cancelledSchedulerWorld.microStepAccumulatorSeconds + stalledFrameSeconds;
    const double preMultiCancelElapsed = cancelledSchedulerWorld.elapsedSimulationSeconds;
    const std::uint64_t preMultiCancelSteps = cancelledSchedulerWorld.completedSimulationSteps;
    if (!runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, stalledFrameSeconds, true)) {
        cleanSchedulerEngine.shutdown();
        cancelledSchedulerEngine.shutdown();
        return false;
    }
    const bool multiStepSchedulerRolledBack =
        (cancelledSchedulerWorld.completedSimulationSteps == preMultiCancelSteps) &&
        (std::abs(cancelledSchedulerWorld.elapsedSimulationSeconds - preMultiCancelElapsed) < 1.0e-12) &&
        (std::abs(cancelledSchedulerWorld.microStepAccumulatorSeconds - expectedRetainedSeconds) < 1.0e-12);
    if (!multiStepSchedulerRolledBack) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 review P2 scheduler multi-step cancel): steps=%llu/%llu elapsed=%.6f/%.6f accumulator=%.6f/%.6f\n",
            static_cast<unsigned long long>(cancelledSchedulerWorld.completedSimulationSteps),
            static_cast<unsigned long long>(preMultiCancelSteps),
            cancelledSchedulerWorld.elapsedSimulationSeconds,
            preMultiCancelElapsed,
            cancelledSchedulerWorld.microStepAccumulatorSeconds,
            expectedRetainedSeconds
        );
        cleanSchedulerEngine.shutdown();
        cancelledSchedulerEngine.shutdown();
        return false;
    }

    // The retry can consume already-recorded time without receiving the interval again.
    if (!runDesktopFrameSequence(cleanSchedulerEngine, cleanSchedulerWorld, stalledFrameSeconds, false) ||
        !runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, 0.0, false)) {
        cleanSchedulerEngine.shutdown();
        cancelledSchedulerEngine.shutdown();
        return false;
    }

    // Pause and queue a manual single-step; cancel its command buffer and verify pendingSingleStepCount
    // and microStepAccumulatorSeconds both roll back cleanly before retrying.
    cleanSchedulerWorld.isSimulationPaused = true;
    cleanSchedulerWorld.pendingSingleStepCount = 1U;
    cancelledSchedulerWorld.isSimulationPaused = true;
    cancelledSchedulerWorld.pendingSingleStepCount = 1U;
    const double preSingleCancelAccumulator = cancelledSchedulerWorld.microStepAccumulatorSeconds;
    const double preSingleCancelElapsed = cancelledSchedulerWorld.elapsedSimulationSeconds;
    const std::uint64_t preSingleCancelSteps = cancelledSchedulerWorld.completedSimulationSteps;
    if (!runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, 1.0 / 60.0, true)) {
        cleanSchedulerEngine.shutdown();
        cancelledSchedulerEngine.shutdown();
        return false;
    }
    const bool singleStepSchedulerRolledBack =
        (cancelledSchedulerWorld.pendingSingleStepCount == 1U) &&
        (cancelledSchedulerWorld.completedSimulationSteps == preSingleCancelSteps) &&
        (std::abs(cancelledSchedulerWorld.elapsedSimulationSeconds - preSingleCancelElapsed) < 1.0e-12) &&
        (std::abs(cancelledSchedulerWorld.microStepAccumulatorSeconds - preSingleCancelAccumulator) < 1.0e-12);
    if (!singleStepSchedulerRolledBack) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 review P2 scheduler single-step cancel): pendingSingleStepCount=%u steps=%llu/%llu accumulator=%.6f/%.6f\n",
            cancelledSchedulerWorld.pendingSingleStepCount,
            static_cast<unsigned long long>(cancelledSchedulerWorld.completedSimulationSteps),
            static_cast<unsigned long long>(preSingleCancelSteps),
            cancelledSchedulerWorld.microStepAccumulatorSeconds,
            preSingleCancelAccumulator
        );
        cleanSchedulerEngine.shutdown();
        cancelledSchedulerEngine.shutdown();
        return false;
    }

    if (!runDesktopFrameSequence(cleanSchedulerEngine, cleanSchedulerWorld, 1.0 / 60.0, false) ||
        !runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, 1.0 / 60.0, false)) {
        cleanSchedulerEngine.shutdown();
        cancelledSchedulerEngine.shutdown();
        return false;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    std::vector<engine::gpu::GpuPlanetCellState> cleanSchedulerPlanetStates;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanSchedulerMantleStates;
    std::vector<engine::gpu::GpuSurfaceCellState> cleanSchedulerSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanSchedulerBoundaryLedger{};
    std::vector<engine::gpu::GpuPlanetCellState> cancelledSchedulerPlanetStates;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> cancelledSchedulerMantleStates;
    std::vector<engine::gpu::GpuSurfaceCellState> cancelledSchedulerSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cancelledSchedulerBoundaryLedger{};
    const bool schedulerDownloaded =
        cleanSchedulerEngine.downloadActivePlanetAndMantleStates(cleanSchedulerPlanetStates, cleanSchedulerMantleStates) &&
        cleanSchedulerEngine.downloadActiveSurfaceStates(cleanSchedulerSurfaceStates) &&
        cleanSchedulerEngine.downloadSurfaceBoundaryLedger(cleanSchedulerBoundaryLedger) &&
        cancelledSchedulerEngine.downloadActivePlanetAndMantleStates(cancelledSchedulerPlanetStates, cancelledSchedulerMantleStates) &&
        cancelledSchedulerEngine.downloadActiveSurfaceStates(cancelledSchedulerSurfaceStates) &&
        cancelledSchedulerEngine.downloadSurfaceBoundaryLedger(cancelledSchedulerBoundaryLedger);
    cleanSchedulerEngine.shutdown();
    cancelledSchedulerEngine.shutdown();

    const bool schedulerStateExact =
        schedulerDownloaded &&
        (cleanSchedulerWorld.completedSimulationSteps == cancelledSchedulerWorld.completedSimulationSteps) &&
        (cleanSchedulerWorld.pendingSingleStepCount == cancelledSchedulerWorld.pendingSingleStepCount) &&
        (std::abs(cleanSchedulerWorld.elapsedSimulationSeconds - cancelledSchedulerWorld.elapsedSimulationSeconds) < 1.0e-12) &&
        (std::abs(cleanSchedulerWorld.microStepAccumulatorSeconds - cancelledSchedulerWorld.microStepAccumulatorSeconds) < 1.0e-12) &&
        (std::memcmp(
             cleanSchedulerPlanetStates.data(),
             cancelledSchedulerPlanetStates.data(),
             cleanSchedulerPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState)
         ) == 0) &&
        (std::memcmp(
             cleanSchedulerMantleStates.data(),
             cancelledSchedulerMantleStates.data(),
             cleanSchedulerMantleStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
         ) == 0);
    if (!schedulerStateExact ||
        !surface::persistence::verifyAllDomainsBitIdentical(
            "desktop scheduler cancelled-submission vs clean run",
            cleanSchedulerSurfaceStates,
            cancelledSchedulerSurfaceStates,
            cleanSchedulerBoundaryLedger,
            cancelledSchedulerBoundaryLedger
        )) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 desktop scheduler parity).\n");
        return false;
    }
    std::printf(
        "[test-gpu] #107 review P2 desktop beginFrameSubmission scheduler rollback: steps=%llu elapsed=%.6fs "
        "pendingSingleStepCount=%u | planetAndMantleBitExact=1 surfaceBitExact=1\n",
        static_cast<unsigned long long>(cancelledSchedulerWorld.completedSimulationSteps),
        cancelledSchedulerWorld.elapsedSimulationSeconds,
        cancelledSchedulerWorld.pendingSingleStepCount
    );
    return true;
}

} // namespace derivean::application::test::clock::scheduling
