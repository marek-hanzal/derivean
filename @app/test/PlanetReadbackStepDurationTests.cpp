// Cohesive GPU planet readback tests for captured step metadata, published diagnostics, and inspection staging (267 lines).
#include "GpuContractTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace derivean::application::test {

namespace {

constexpr double capturedStepDurationSeconds = 0.005;
constexpr double newerStepDurationSeconds = 0.020;
constexpr glm::vec3 probeRayOriginMeters{0.0f, 2.0f, 0.0f};
constexpr glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};

double readPublishedPlanetCourantNumber(const engine::world::SimulationWorldState& worldState) {
    return simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState
    ).courantFriedrichsLewyNumber;
}

bool verifyAsynchronousReadback(const render::device::GraphicsDevice& graphicsDevice) {
    std::array<double, 2> capturedCourantNumbers{};
    std::array<double, 2> publishedCourantNumbers{};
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
        publishedCourantNumbers[caseIndex] = readPublishedPlanetCourantNumber(worldState);
    }
    const bool passed = snapshotsMatch && capturedCourantNumbers[0] > 0.0 &&
        capturedCourantNumbers[0] == capturedCourantNumbers[1] && capturedCourantNumbers == publishedCourantNumbers;
    std::fprintf(
        passed ? stdout : stderr,
        "[test-gpu] #171/#334 async snapshot: %s, immediate Courant=%.9g/%.9g, delayed Courant=%.9g/%.9g\n",
        passed ? "PASS" : "FAIL", capturedCourantNumbers[0], publishedCourantNumbers[0],
        capturedCourantNumbers[1], publishedCourantNumbers[1]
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
        const double publishedCommittedCourantNumber = readPublishedPlanetCourantNumber(worldState);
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
                diagnostics.courantFriedrichsLewyNumber == committedCourantNumber &&
                readPublishedPlanetCourantNumber(worldState) == committedCourantNumber;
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
        const bool committedMatchesPublished = committedCourantNumber > 0.0 &&
            committedCourantNumber == publishedCommittedCourantNumber;
        const bool readbackPassed = committedMatchesPublished && matchedWhileRecording && matchedAfterRollback;
        std::fprintf(
            readbackPassed ? stdout : stderr,
            "[test-gpu] #171/#334 blocking snapshot: %s, recording=%s, rollback=%s, "
            "committed Courant=%.9g/%.9g, read Courant=%.9g\n",
            readbackPassed ? "PASS" : "FAIL", matchedWhileRecording ? "PASS" : "FAIL", matchedAfterRollback ? "PASS" : "FAIL",
            committedCourantNumber, publishedCommittedCourantNumber, openCommandBufferCourantNumber
        );
        return readbackPassed;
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

bool verifyBlockingPlanetInspectionPreservesAsyncSnapshot(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    const auto submitFrame = [&](SDL_GPUCommandBuffer* commandBuffer, bool requestPlanetSnapshot) {
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(submittedFence, requestPlanetSnapshot, &worldState);
        return submittedFence != nullptr;
    };
    SDL_GPUCommandBuffer* capturedCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (capturedCommandBuffer == nullptr) {
        return false;
    }
    constexpr double snapshotSeconds = 1.0;
    engine::world::advanceWorldSimulationClock(worldState, snapshotSeconds);
    ++worldState.completedSimulationSteps;
    simulationEngine.dispatchFrameSimulation(
        capturedCommandBuffer, worldState, snapshotSeconds, probeRayOriginMeters, probeRayDirectionUnit, true
    );
    std::vector<engine::gpu::GpuPlanetCellState> capturedPlanetCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> capturedMantleLayers;
    if (!submitFrame(capturedCommandBuffer, true) ||
        !simulationEngine.downloadActivePlanetAndMantleStates(capturedPlanetCells, capturedMantleLayers)) {
        return false;
    }

    // The reported ten-year jump makes the captured and later payloads distinguishable.
    constexpr double thermalJumpSeconds = 10.0 * 365.25 * 86400.0;
    SDL_GPUCommandBuffer* newerCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (newerCommandBuffer == nullptr) {
        return false;
    }
    simulationEngine.dispatchRadiativeTimeJump(newerCommandBuffer, worldState, thermalJumpSeconds);
    std::vector<engine::gpu::GpuPlanetCellState> newerPlanetCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> newerMantleLayers;
    if (!submitFrame(newerCommandBuffer, false) ||
        !simulationEngine.downloadActivePlanetAndMantleStates(newerPlanetCells, newerMantleLayers)) {
        return false;
    }

    SDL_GPUCommandBuffer* openCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (openCommandBuffer == nullptr) {
        return false;
    }
    simulationEngine.dispatchRadiativeTimeJump(openCommandBuffer, worldState, thermalJumpSeconds);
    std::vector<engine::gpu::GpuPlanetCellState> inspectedPlanetCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> inspectedMantleLayers;
    const bool inspectedWhileRecording = simulationEngine.downloadActivePlanetAndMantleStates(
        inspectedPlanetCells, inspectedMantleLayers, openCommandBuffer
    );
    const bool cancelled = SDL_CancelGPUCommandBuffer(openCommandBuffer);
    simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
    const auto identical = [](const auto& first, const auto& second) {
        return first.size() == second.size() &&
            std::memcmp(first.data(), second.data(), first.size() * sizeof(first.front())) == 0;
    };
    const bool matchedSubmittedPair = inspectedWhileRecording && cancelled &&
        identical(inspectedPlanetCells, newerPlanetCells) && identical(inspectedMantleLayers, newerMantleLayers);

    simulationEngine.pollCompletedReadbacks(worldState, true);
    const auto& published = worldState.currentPlanetState;
    bool matchedCapturedSnapshot = published.completedStepCount == 1ULL &&
        worldState.latestPlanetDiagnostics.completedStepCount == 1ULL &&
        published.elapsedTimeSeconds == snapshotSeconds && worldState.lastSyncedPlanetTimeSeconds == snapshotSeconds;
    double maximumTemperatureChangeKelvin = 0.0;
    double maximumMantleTemperatureChangeKelvin = 0.0;
    double maximumPublicationErrorKelvin = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < capturedPlanetCells.size(); ++cellIndex) {
        const double capturedTemperatureKelvin = capturedPlanetCells[cellIndex].temperatureKelvin;
        const auto& capturedMantle = capturedMantleLayers[cellIndex];
        const auto& newerMantle = newerMantleLayers[cellIndex];
        const double capturedLowerMantleDeltaKelvin =
            static_cast<double>(capturedMantle.lowerMantleDeltaHigh) + capturedMantle.lowerMantleDeltaLow;
        const double newerLowerMantleDeltaKelvin =
            static_cast<double>(newerMantle.lowerMantleDeltaHigh) + newerMantle.lowerMantleDeltaLow;
        maximumTemperatureChangeKelvin = std::max(
            maximumTemperatureChangeKelvin, std::abs(newerPlanetCells[cellIndex].temperatureKelvin - capturedTemperatureKelvin)
        );
        maximumMantleTemperatureChangeKelvin = std::max(
            maximumMantleTemperatureChangeKelvin, std::abs(newerLowerMantleDeltaKelvin - capturedLowerMantleDeltaKelvin)
        );
        maximumPublicationErrorKelvin = std::max(
            maximumPublicationErrorKelvin, std::abs(published.temperatureKelvin[cellIndex] - capturedTemperatureKelvin)
        );
        matchedCapturedSnapshot = matchedCapturedSnapshot &&
            published.temperatureKelvin[cellIndex] == capturedTemperatureKelvin &&
            published.lowerMantleTemperatureDeltaKelvin[cellIndex] == capturedLowerMantleDeltaKelvin;
    }
    const bool passed = matchedSubmittedPair && matchedCapturedSnapshot &&
        maximumTemperatureChangeKelvin > 1.0 && maximumMantleTemperatureChangeKelvin > 0.0;
    std::fprintf(passed ? stdout : stderr,
        "[test-gpu] #343 planet inspection: %s, open frame pair=%s, published step=%llu at %.3f s, "
        "temperature change %.6f K, mantle change %.9g K, publication error %.6f K\n",
        passed ? "PASS" : "FAIL", matchedSubmittedPair ? "PASS" : "FAIL",
        static_cast<unsigned long long>(published.completedStepCount), published.elapsedTimeSeconds,
        maximumTemperatureChangeKelvin, maximumMantleTemperatureChangeKelvin, maximumPublicationErrorKelvin);
    return passed;
}

} // namespace derivean::application::test
