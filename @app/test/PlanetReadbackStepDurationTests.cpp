#include "GpuContractTests.hpp"

#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <array>
#include <cstdio>

namespace derivean::application::test {

namespace {

constexpr double capturedStepDurationSeconds = 0.005;
constexpr double newerStepDurationSeconds = 0.020;
constexpr glm::vec3 probeRayOriginMeters{0.0f, 2.0f, 0.0f};
constexpr glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};

bool verifyAsynchronousReadback(const render::device::GraphicsDevice& graphicsDevice) {
    std::array<double, 2> capturedCourantNumbers{};
    bool snapshotsMatch = true;
    for (std::size_t caseIndex = 0U; caseIndex < capturedCourantNumbers.size(); ++caseIndex) {
        auto worldState = engine::world::createInitialSimulationWorld(42ULL);
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        const auto submitLiveFrame = [&](double durationSeconds, bool requestPlanetSnapshot) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            const double stepDurationSeconds = engine::world::consumeFrameSimulationDeltaSeconds(
                worldState, durationSeconds
            );
            simulationEngine.dispatchFrameSimulation(
                commandBuffer, worldState, stepDurationSeconds,
                probeRayOriginMeters, probeRayDirectionUnit, requestPlanetSnapshot
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, requestPlanetSnapshot, &worldState);
            return fence != nullptr && stepDurationSeconds == durationSeconds;
        };

        const bool delayPublication = caseIndex == 1U;
        if (!submitLiveFrame(capturedStepDurationSeconds, true) ||
            (delayPublication && !submitLiveFrame(newerStepDurationSeconds, false))) {
            return false;
        }
        simulationEngine.pollCompletedReadbacks(worldState, true);
        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        snapshotsMatch = snapshotsMatch && diagnostics.elapsedTimeSeconds == capturedStepDurationSeconds &&
            diagnostics.completedStepCount == 1ULL;
        capturedCourantNumbers[caseIndex] = diagnostics.courantFriedrichsLewyNumber;
    }
    const bool passed = snapshotsMatch && capturedCourantNumbers[0] > 0.0 &&
        capturedCourantNumbers[0] == capturedCourantNumbers[1];
    std::fprintf(
        passed ? stdout : stderr,
        "[test-gpu] #171 async snapshot: %s, immediate Courant=%.9g, delayed Courant=%.9g\n",
        passed ? "PASS" : "FAIL", capturedCourantNumbers[0], capturedCourantNumbers[1]
    );
    return passed;
}

bool verifyBlockingReadback(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    render::simulation::GpuSimulationResources resources;
    render::simulation::SurfaceRegionPersistenceState persistence;
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    const auto recordLiveFrame = [&](SDL_GPUCommandBuffer* commandBuffer, double durationSeconds) {
        const double stepDurationSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, durationSeconds);
        render::simulation::dispatchFrameSimulation(
            commandBuffer, resources, persistence, worldState, stepDurationSeconds,
            probeRayOriginMeters, probeRayDirectionUnit, false
        );
    };
    const bool passed = [&] {
        SDL_GPUCommandBuffer* firstCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (firstCommandBuffer == nullptr) {
            return false;
        }
        recordLiveFrame(firstCommandBuffer, capturedStepDurationSeconds);
        SDL_GPUFence* firstFence = SDL_SubmitGPUCommandBufferAndAcquireFence(firstCommandBuffer);
        render::simulation::trackSubmittedFence(resources, persistence, firstFence, false, &worldState);
        if (firstFence == nullptr || !render::simulation::syncCurrentPlanetStateBlocking(resources, worldState)) {
            return false;
        }
        const double committedCourantNumber = worldState.latestPlanetDiagnostics.courantFriedrichsLewyNumber;
        const auto committedDepth = worldState.currentPlanetState.fluidDepthMeters;
        const auto committedEnthalpy = worldState.currentPlanetState.depthTemperatureProduct;

        SDL_GPUCommandBuffer* openCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (openCommandBuffer == nullptr) {
            return false;
        }
        const auto matchesCommittedState = [&] {
            const auto& diagnostics = worldState.latestPlanetDiagnostics;
            return diagnostics.elapsedTimeSeconds == capturedStepDurationSeconds &&
                diagnostics.completedStepCount == 1ULL &&
                worldState.currentPlanetState.fluidDepthMeters == committedDepth &&
                worldState.currentPlanetState.depthTemperatureProduct == committedEnthalpy &&
                committedCourantNumber > 0.0 && diagnostics.courantFriedrichsLewyNumber == committedCourantNumber;
        };
        recordLiveFrame(openCommandBuffer, newerStepDurationSeconds);
        const bool matchedWhileRecording =
            render::simulation::syncCurrentPlanetStateBlocking(resources, worldState, openCommandBuffer) &&
            matchesCommittedState();
        const double openCommandBufferCourantNumber = worldState.latestPlanetDiagnostics.courantFriedrichsLewyNumber;
        const bool cancelled = SDL_CancelGPUCommandBuffer(openCommandBuffer);
        render::simulation::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
        const bool matchedAfterRollback = cancelled &&
            render::simulation::syncCurrentPlanetStateBlocking(resources, worldState) && matchesCommittedState();
        std::fprintf(
            matchedWhileRecording && matchedAfterRollback ? stdout : stderr,
            "[test-gpu] #171 blocking snapshot: recording=%s, rollback=%s, committed Courant=%.9g, read Courant=%.9g\n",
            matchedWhileRecording ? "PASS" : "FAIL", matchedAfterRollback ? "PASS" : "FAIL",
            committedCourantNumber, openCommandBufferCourantNumber
        );
        return matchedWhileRecording && matchedAfterRollback;
    }();
    render::simulation::releaseGpuSimulationResources(resources);
    return passed;
}

} // namespace

bool verifyPlanetReadbackStepDuration171(const render::device::GraphicsDevice& graphicsDevice) {
    const bool asynchronousPassed = verifyAsynchronousReadback(graphicsDevice);
    const bool blockingPassed = verifyBlockingReadback(graphicsDevice);
    return asynchronousPassed && blockingPassed;
}

} // namespace derivean::application::test
