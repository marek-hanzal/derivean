#include "GpuContractTests.hpp"

#include "world/fn/SimulationWorldFunctions.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::application::test {

bool verifyDeferredPlanetReadbackAcrossFrameSteps(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    auto recordFrame = [&](std::uint32_t stepCount, bool requestPlanetSnapshot) -> SDL_GPUCommandBuffer* {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return nullptr;
        }
        simulationEngine.beginFrameSubmission(commandBuffer, worldState);
        for (std::uint32_t stepIndex = 0U; stepIndex < stepCount; ++stepIndex) {
            engine::world::advanceWorldSimulationClock(worldState, engine::world::kCanonicalMicroStepSeconds);
            ++worldState.completedSimulationSteps;
            simulationEngine.dispatchFrameSimulation(
                commandBuffer,
                worldState,
                engine::world::kCanonicalMicroStepSeconds,
                glm::vec3{0.0f, 2.0f, 0.0f},
                glm::vec3{0.0f, -0.5f, -0.866f},
                requestPlanetSnapshot && stepIndex + 1U == stepCount
            );
        }
        return commandBuffer;
    };

    auto submitFrame = [&](std::uint32_t stepCount, bool requestPlanetSnapshot) {
        SDL_GPUCommandBuffer* commandBuffer = recordFrame(stepCount, requestPlanetSnapshot);
        if (commandBuffer == nullptr) {
            return false;
        }
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(submittedFence, requestPlanetSnapshot, &worldState);
        return submittedFence != nullptr;
    };

    auto snapshotMatches = [&](std::uint64_t expectedStepCount) {
        const double expectedTimeSeconds =
            static_cast<double>(expectedStepCount) * engine::world::kCanonicalMicroStepSeconds;
        return worldState.currentPlanetState.completedStepCount == expectedStepCount &&
               worldState.latestPlanetDiagnostics.completedStepCount == expectedStepCount &&
               std::abs(worldState.lastSyncedPlanetTimeSeconds - expectedTimeSeconds) <= 1.0e-12 &&
               std::abs(worldState.currentPlanetState.elapsedTimeSeconds - expectedTimeSeconds) <= 1.0e-12 &&
               worldState.latestPlanetDiagnostics.courantFriedrichsLewyNumber > 0.0;
    };

    if (!submitFrame(1U, true) || !submitFrame(1U, true)) {
        return false;
    }
    // The second request arrives while the first fence is owned by the engine, regardless of GPU latency.
    simulationEngine.pollCompletedReadbacks(worldState, true);
    if (!snapshotMatches(1ULL)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#200 initial in-flight snapshot)\n");
        return false;
    }
    const double firstRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;

    if (!submitFrame(2U, false)) {
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    const double deferredRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    if (worldState.completedSimulationSteps != 4ULL || !snapshotMatches(3ULL) ||
        !(deferredRadiatedEnergyJoules > firstRadiatedEnergyJoules)) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#200 deferred snapshot): world step=%llu snapshot step=%llu at %.9f s\n",
            static_cast<unsigned long long>(worldState.completedSimulationSteps),
            static_cast<unsigned long long>(worldState.currentPlanetState.completedStepCount),
            worldState.lastSyncedPlanetTimeSeconds
        );
        return false;
    }
    if (!simulationEngine.syncCurrentPlanetStateBlocking(worldState) || !snapshotMatches(4ULL) ||
        !(worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules > deferredRadiatedEnergyJoules)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#200 deferred copy must predate the final step)\n");
        return false;
    }

    if (!submitFrame(1U, true) || !submitFrame(1U, true)) {
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    SDL_GPUCommandBuffer* cancelledCommandBuffer = recordFrame(2U, false);
    if (cancelledCommandBuffer == nullptr) {
        return false;
    }
    const bool commandBufferCancelled = SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
    simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
    if (!commandBufferCancelled || worldState.completedSimulationSteps != 6ULL || !snapshotMatches(5ULL) ||
        !submitFrame(2U, false)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#200 cancelled frame did not restore the deferred request)\n");
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    if (worldState.completedSimulationSteps != 8ULL || !snapshotMatches(7ULL)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#200 cancelled deferred snapshot retry)\n");
        return false;
    }

    if (!submitFrame(1U, true) || !submitFrame(1U, true)) {
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    if (!snapshotMatches(9ULL) || !submitFrame(2U, true)) {
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    if (worldState.completedSimulationSteps != 12ULL || !snapshotMatches(12ULL)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#200 later explicit copy must publish its own snapshot)\n");
        return false;
    }

    const double explicitRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    if (!simulationEngine.syncCurrentPlanetStateBlocking(worldState) || !snapshotMatches(12ULL) ||
        worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules != explicitRadiatedEnergyJoules) {
        std::fprintf(stderr, "[test-gpu] FAILED (#200 explicit copy bytes differ from blocking snapshot)\n");
        return false;
    }

    std::printf("[test-gpu] #200 deferred capture, cancelled frame retry and last explicit copy: PASS\n");
    return true;
}

} // namespace derivean::application::test
