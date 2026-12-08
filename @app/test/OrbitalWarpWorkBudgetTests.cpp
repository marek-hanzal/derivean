#include "GpuContractTests.hpp"
#include "clock/warp/OrbitalJumpPreview.hpp"

#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double secondsPerJulianYear = 365.25 * 86400.0;
constexpr double canonicalStepYears = 1'000.0;
constexpr double startYears = 11'000.0;
constexpr std::uint32_t queuedStepCount = 8U;

engine::world::SimulationWorldState makeWarpWorld(bool enableMantleDiffusion) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    worldState.isSimulationPaused = true;
    engine::world::setWorldSimulationClockSeconds(worldState, startYears * secondsPerJulianYear);
    worldState.initialPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
    worldState.initialPlanetState.elapsedSimulationClock = engine::world::readWorldSimulationClock(worldState);
    worldState.currentPlanetState = worldState.initialPlanetState;
    if (!enableMantleDiffusion) {
        auto& interior = worldState.planetConfiguration.interiorConfiguration;
        interior.upperMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        interior.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        interior.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;
    }
    engine::world::queueOrbitalTimeWarpDuration(worldState, queuedStepCount * canonicalStepYears * secondsPerJulianYear);
    return worldState;
}

std::uint32_t dispatchWarpFrame(
    SDL_GPUDevice* device,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maximumSteps,
    bool cancel,
    OrbitalJumpPreview* preview = nullptr,
    bool requestSnapshot = false
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] #140 acquire failed: %s\n", SDL_GetError());
        return 0U;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    const std::uint32_t steps = simulationEngine.dispatchOrbitalTimeWarpBudget(
        commandBuffer, worldState, maximumSteps
    );
    if (requestSnapshot) {
        simulationEngine.dispatchFrameSimulation(
            commandBuffer, worldState, 0.0, {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, true
        );
    }
    const bool previewRecorded = preview == nullptr || preview->record(commandBuffer, simulationEngine, worldState);
    if (cancel || !previewRecorded) {
        const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
        if (preview != nullptr) {
            preview->resolve(commandBuffer, false);
        }
        simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
        return cancelled && previewRecorded ? steps : 0U;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (preview != nullptr) {
        preview->resolve(commandBuffer, fence != nullptr);
    }
    const bool completed = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, requestSnapshot, &worldState);
    if (requestSnapshot) {
        simulationEngine.pollCompletedReadbacks(worldState, false);
    }
    if (!completed) {
        std::fprintf(stderr, "[test-gpu] #140 warp submission failed: %s\n", SDL_GetError());
    }
    return completed ? steps : 0U;
}

bool verifyStopAndStartAnotherJump(
    SDL_GPUDevice* device,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    OrbitalJumpPreview& preview
) {
    using namespace engine::world;
    using namespace simulation::time;
    constexpr double centurySeconds = 100.0 * secondsPerJulianYear;
    queueOrbitalTimeWarpDuration(worldState, 1'000'000'000.0 * secondsPerJulianYear);
    const auto startClock = readWorldSimulationClock(worldState);
    worldState.isSimulationPaused = false;
    constexpr std::uint32_t sampleBatchCount = 120U;
    const auto sampleStart = SDL_GetTicksNS();
    for (std::uint32_t batch = 0; batch < sampleBatchCount; ++batch) {
        if (dispatchWarpFrame(device, simulationEngine, worldState, 32U, false, &preview, true) != 1U) {
            return false;
        }
    }
    const double sampleWallSeconds = static_cast<double>(SDL_GetTicksNS() - sampleStart) * 1.0e-9;
    std::printf(
        "[test-gpu] #196 1 Gy sample: %u batches (%g y) in %.3f s; projected %.2f h at sample throughput.\n",
        sampleBatchCount, sampleBatchCount * canonicalStepYears, sampleWallSeconds,
        sampleWallSeconds * 1'000'000.0 / (sampleBatchCount * 3600.0)
    );
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        return false;
    }
    const auto steps = simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, 1U);
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, 0.0, {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, true
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, true, &worldState, true);
    if (fence == nullptr || steps != 1U || !simulationEngine.hasOrbitalTimeJumpBatchInFlight()) {
        return false;
    }

    const auto stopStart = SDL_GetTicksNS();
    stopOrbitalTimeJump(worldState);
    const auto stoppedClock = readWorldSimulationClock(worldState);
    simulationEngine.pollCompletedReadbacks(worldState, true);
    const auto stopWaitMilliseconds = static_cast<double>(SDL_GetTicksNS() - stopStart) * 1.0e-6;
    if (!worldState.isSimulationPaused || worldState.orbitalTimeJump ||
        simulationEngine.hasOrbitalTimeJumpBatchInFlight() ||
        computeSimulationClockDifferenceSeconds(stoppedClock, startClock) !=
            (sampleBatchCount + 1U) * canonicalStepYears * secondsPerJulianYear ||
        !areSimulationClocksEqual(stoppedClock, worldState.latestPlanetDiagnostics.elapsedSimulationClock) ||
        dispatchWarpFrame(device, simulationEngine, worldState, 32U, false) != 0U) {
        std::fprintf(stderr, "[test-gpu] #196 Stop did not preserve the completed batch.\n");
        return false;
    }

    queueOrbitalTimeWarpDuration(worldState, centurySeconds);
    queueOrbitalTimeWarpDuration(worldState, centurySeconds);
    const bool finished = dispatchWarpFrame(device, simulationEngine, worldState, 32U, false, &preview, true) == 1U &&
        !worldState.orbitalTimeJump &&
        computeSimulationClockDifferenceSeconds(readWorldSimulationClock(worldState), stoppedClock) == centurySeconds &&
        areSimulationClocksEqual(readWorldSimulationClock(worldState), worldState.latestPlanetDiagnostics.elapsedSimulationClock);
    std::printf("[test-gpu] #196 Stop waited %.2f ms for final batch; exact +100 y from that clock: %s\n",
        stopWaitMilliseconds, finished ? "PASS" : "FAIL");
    return finished;
}

template <typename State>
bool haveSameState(const std::vector<State>& first, const std::vector<State>& second) {
    return !first.empty() && first.size() == second.size() &&
        std::memcmp(first.data(), second.data(), first.size() * sizeof(State)) == 0;
}

} // namespace

bool verifyOrbitalWarpWorkBudget(const render::device::GraphicsDevice& graphicsDevice) {
    const auto device = graphicsDevice.deviceHandle();
    OrbitalJumpPreview preview(graphicsDevice);
    auto diffusiveWorld = makeWarpWorld(true);
    auto inlineWorld = makeWarpWorld(false);
    auto controlWorld = makeWarpWorld(true);
    auto inlineControlWorld = makeWarpWorld(false);
    render::simulation::GpuSimulationEngine diffusiveEngine;
    render::simulation::GpuSimulationEngine inlineEngine;
    render::simulation::GpuSimulationEngine controlEngine;
    render::simulation::GpuSimulationEngine inlineControlEngine;
    if (!preview.isReady() || !diffusiveEngine.initialize(graphicsDevice, diffusiveWorld) ||
        !inlineEngine.initialize(graphicsDevice, inlineWorld) ||
        !controlEngine.initialize(graphicsDevice, controlWorld) ||
        !inlineControlEngine.initialize(graphicsDevice, inlineControlWorld)) {
        std::fprintf(stderr, "[test-gpu] #140 could not initialize warp budget fixtures\n");
        return false;
    }

    constexpr std::uint32_t desktopStepLimit = 32U;
    const double requestedSeconds = engine::world::remainingOrbitalTimeJumpSeconds(diffusiveWorld);
    const std::uint32_t cancelledSteps = dispatchWarpFrame(device, diffusiveEngine, diffusiveWorld, desktopStepLimit, true);
    const bool restoredCancelledFrame = cancelledSteps > 0U &&
        diffusiveWorld.elapsedSimulationSeconds == startYears * secondsPerJulianYear &&
        engine::world::remainingOrbitalTimeJumpSeconds(diffusiveWorld) == requestedSeconds && diffusiveWorld.orbitalTimeJump &&
        diffusiveWorld.completedSimulationSteps == 0ULL && diffusiveWorld.orbitalMacroEpoch == 0ULL;

    const std::uint32_t firstDiffusiveSteps = dispatchWarpFrame(device, diffusiveEngine, diffusiveWorld, desktopStepLimit, false);
    const std::uint32_t firstInlineSteps = dispatchWarpFrame(device, inlineEngine, inlineWorld, desktopStepLimit, false);
    const double secondsPerStep = canonicalStepYears * secondsPerJulianYear;
    if (!restoredCancelledFrame || firstDiffusiveSteps == 0U || firstDiffusiveSteps != cancelledSteps ||
        firstDiffusiveSteps >= firstInlineSteps || firstInlineSteps != queuedStepCount ||
        diffusiveWorld.completedSimulationSteps != firstDiffusiveSteps ||
        diffusiveWorld.elapsedSimulationSeconds != startYears * secondsPerJulianYear + firstDiffusiveSteps * secondsPerStep ||
        engine::world::remainingOrbitalTimeJumpSeconds(diffusiveWorld) != requestedSeconds - firstDiffusiveSteps * secondsPerStep ||
        !diffusiveWorld.orbitalTimeJump) {
        std::fprintf(stderr, "[test-gpu] #140 GPU work budget: rollback=%d cancelled=%u diffusive=%u inline=%u pending=%.0f y\n",
            restoredCancelledFrame, cancelledSteps, firstDiffusiveSteps, firstInlineSteps,
            engine::world::remainingOrbitalTimeJumpSeconds(diffusiveWorld) / secondsPerJulianYear);
        return false;
    }

    std::uint32_t totalDiffusiveSteps = firstDiffusiveSteps;
    while (totalDiffusiveSteps < queuedStepCount) {
        const std::uint32_t steps = dispatchWarpFrame(device, diffusiveEngine, diffusiveWorld, desktopStepLimit, false);
        if (steps == 0U || steps > queuedStepCount - totalDiffusiveSteps) {
            std::fprintf(stderr, "[test-gpu] #140 deferred warp failed to drain in canonical steps\n");
            return false;
        }
        totalDiffusiveSteps += steps;
    }
    for (std::uint32_t stepIndex = 0U; stepIndex < queuedStepCount; ++stepIndex) {
        auto* const selectedPreview = stepIndex % 3U == 0U ? &preview : nullptr;
        if (dispatchWarpFrame(device, controlEngine, controlWorld, 1U, false, selectedPreview) != 1U ||
            dispatchWarpFrame(device, inlineControlEngine, inlineControlWorld, 1U, false, selectedPreview) != 1U) {
            std::fprintf(stderr, "[test-gpu] #140 single-step control or live GPU preview failed\n");
            return false;
        }
    }

    std::vector<engine::gpu::GpuPlanetCellState> diffusivePlanet, controlPlanet;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> diffusiveMantle, controlMantle;
    const bool bitIdentical = diffusiveEngine.downloadActivePlanetAndMantleStates(diffusivePlanet, diffusiveMantle) &&
        controlEngine.downloadActivePlanetAndMantleStates(controlPlanet, controlMantle) &&
        haveSameState(diffusivePlanet, controlPlanet) && haveSameState(diffusiveMantle, controlMantle);
    std::vector<engine::gpu::GpuPlanetCellState> inlinePlanet, inlineControlPlanet;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> inlineMantle, inlineControlMantle;
    const bool batchAndPreviewIndependent =
        inlineEngine.downloadActivePlanetAndMantleStates(inlinePlanet, inlineMantle) &&
        inlineControlEngine.downloadActivePlanetAndMantleStates(inlineControlPlanet, inlineControlMantle) &&
        haveSameState(inlinePlanet, inlineControlPlanet) && haveSameState(inlineMantle, inlineControlMantle);
    const bool conserved = diffusiveEngine.syncCurrentPlanetStateBlocking(diffusiveWorld) &&
        std::abs(diffusiveWorld.latestPlanetDiagnostics.relativeMassDrift) < 1.0e-6 &&
        std::abs(diffusiveWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        std::abs(diffusiveWorld.latestPlanetDiagnostics.relativeCrustMantleMassDrift) < 1.0e-6;
    const bool completed = conserved && batchAndPreviewIndependent && diffusiveWorld.completedSimulationSteps == queuedStepCount &&
        diffusiveWorld.elapsedSimulationSeconds == (startYears + queuedStepCount * canonicalStepYears) * secondsPerJulianYear &&
        engine::world::remainingOrbitalTimeJumpSeconds(diffusiveWorld) == 0.0 && !diffusiveWorld.orbitalTimeJump && bitIdentical;
    std::printf("[test-gpu] #140 work budget: %s | first-frame steps diffusion=%u inline=%u | rollback=1 planetAndMantleBitExact=%d\n",
        completed ? "PASS" : "FAIL", firstDiffusiveSteps, firstInlineSteps, bitIdentical);
    std::printf("[test-gpu] #196 different batch/preview cadence bit-exact=%d, mass and energy conserved=%d\n",
        batchAndPreviewIndependent, conserved);
    return completed && verifyStopAndStartAnotherJump(device, diffusiveEngine, diffusiveWorld, preview);
}

} // namespace derivean::application::test
