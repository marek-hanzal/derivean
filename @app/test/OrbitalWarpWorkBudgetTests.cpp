#include "GpuContractTests.hpp"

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
    double frameDeltaSeconds = 0.0
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] #140 acquire failed: %s\n", SDL_GetError());
        return 0U;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    const std::uint32_t steps = simulationEngine.dispatchOrbitalTimeWarpBudget(
        commandBuffer, worldState, frameDeltaSeconds, maximumSteps
    );
    if (cancel) {
        const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
        return cancelled ? steps : 0U;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool completed = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (!completed) {
        std::fprintf(stderr, "[test-gpu] #140 warp submission failed: %s\n", SDL_GetError());
    }
    return completed ? steps : 0U;
}

bool verifyPauseWithContinuousBacklog(
    SDL_GPUDevice* device,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t desktopStepLimit
) {
    constexpr double frameDeltaSeconds = 1.0 / 60.0;
    constexpr double stepSeconds = canonicalStepYears * secondsPerJulianYear;
    engine::world::setOrbitalWarpRate(worldState, 1'000'000.0 * secondsPerJulianYear);
    const std::uint32_t initialSteps = dispatchWarpFrame(
        device, simulationEngine, worldState, desktopStepLimit, false, frameDeltaSeconds
    );
    const double continuousBacklogSeconds = worldState.pendingContinuousOrbitalWarpSeconds;
    const double timeBeforePauseSeconds = worldState.elapsedSimulationSeconds;
    if (initialSteps == 0U || continuousBacklogSeconds < stepSeconds ||
        continuousBacklogSeconds != worldState.pendingOrbitalWarpSeconds) {
        std::fprintf(stderr, "[test-gpu] #140 could not establish a continuous warp backlog\n");
        return false;
    }

    worldState.isSimulationPaused = true;
    if (engine::world::hasActiveOrbitalTimeWarpWork(worldState) ||
        dispatchWarpFrame(device, simulationEngine, worldState, desktopStepLimit, false, frameDeltaSeconds) != 0U ||
        worldState.elapsedSimulationSeconds != timeBeforePauseSeconds ||
        worldState.pendingOrbitalWarpSeconds != continuousBacklogSeconds) {
        std::fprintf(stderr, "[test-gpu] #140 paused warp consumed continuous time\n");
        return false;
    }

    engine::world::queueOrbitalTimeWarpDuration(worldState, stepSeconds);
    if (!engine::world::hasActiveOrbitalTimeWarpWork(worldState) ||
        dispatchWarpFrame(device, simulationEngine, worldState, desktopStepLimit, false, frameDeltaSeconds) != 1U ||
        engine::world::hasActiveOrbitalTimeWarpWork(worldState) ||
        worldState.elapsedSimulationSeconds != timeBeforePauseSeconds + stepSeconds ||
        worldState.pendingOrbitalWarpSeconds != continuousBacklogSeconds ||
        worldState.pendingContinuousOrbitalWarpSeconds != continuousBacklogSeconds) {
        std::fprintf(stderr, "[test-gpu] #140 paused explicit jump did not preserve continuous time\n");
        return false;
    }

    worldState.isSimulationPaused = false;
    if (dispatchWarpFrame(device, simulationEngine, worldState, desktopStepLimit, true, frameDeltaSeconds) == 0U ||
        worldState.pendingOrbitalWarpSeconds != continuousBacklogSeconds ||
        worldState.pendingContinuousOrbitalWarpSeconds != continuousBacklogSeconds ||
        worldState.elapsedSimulationSeconds != timeBeforePauseSeconds + stepSeconds) {
        std::fprintf(stderr, "[test-gpu] #140 rollback lost continuous backlog provenance\n");
        return false;
    }
    const std::uint32_t resumedSteps = dispatchWarpFrame(device, simulationEngine, worldState, desktopStepLimit, false);
    if (resumedSteps == 0U ||
        worldState.elapsedSimulationSeconds != timeBeforePauseSeconds + (1U + resumedSteps) * stepSeconds ||
        worldState.pendingContinuousOrbitalWarpSeconds != continuousBacklogSeconds - resumedSteps * stepSeconds) {
        std::fprintf(stderr, "[test-gpu] #140 resumed warp did not consume the retained continuous time\n");
        return false;
    }
    std::printf("[test-gpu] #140 continuous backlog: PASS | paused=%0.f y | explicit=1 resumed=%u rollback=1\n",
        continuousBacklogSeconds / secondsPerJulianYear, resumedSteps);
    return true;
}

template <typename State>
bool haveSameState(const std::vector<State>& first, const std::vector<State>& second) {
    return !first.empty() && first.size() == second.size() &&
        std::memcmp(first.data(), second.data(), first.size() * sizeof(State)) == 0;
}

} // namespace

bool verifyOrbitalWarpWorkBudget(const render::device::GraphicsDevice& graphicsDevice) {
    const auto device = graphicsDevice.deviceHandle();
    auto diffusiveWorld = makeWarpWorld(true);
    auto inlineWorld = makeWarpWorld(false);
    auto controlWorld = makeWarpWorld(true);
    render::simulation::GpuSimulationEngine diffusiveEngine;
    render::simulation::GpuSimulationEngine inlineEngine;
    render::simulation::GpuSimulationEngine controlEngine;
    if (!diffusiveEngine.initialize(graphicsDevice, diffusiveWorld) ||
        !inlineEngine.initialize(graphicsDevice, inlineWorld) ||
        !controlEngine.initialize(graphicsDevice, controlWorld)) {
        std::fprintf(stderr, "[test-gpu] #140 could not initialize warp budget fixtures\n");
        return false;
    }

    constexpr std::uint32_t desktopStepLimit = 32U;
    const double requestedSeconds = diffusiveWorld.pendingOrbitalWarpSeconds;
    const std::uint32_t cancelledSteps = dispatchWarpFrame(device, diffusiveEngine, diffusiveWorld, desktopStepLimit, true);
    const bool restoredCancelledFrame = cancelledSteps > 0U &&
        diffusiveWorld.elapsedSimulationSeconds == startYears * secondsPerJulianYear &&
        diffusiveWorld.pendingOrbitalWarpSeconds == requestedSeconds && diffusiveWorld.isPendingOrbitalWarpGeological &&
        diffusiveWorld.completedSimulationSteps == 0ULL && diffusiveWorld.orbitalMacroEpoch == 0ULL;

    const std::uint32_t firstDiffusiveSteps = dispatchWarpFrame(device, diffusiveEngine, diffusiveWorld, desktopStepLimit, false);
    const std::uint32_t firstInlineSteps = dispatchWarpFrame(device, inlineEngine, inlineWorld, desktopStepLimit, false);
    const double secondsPerStep = canonicalStepYears * secondsPerJulianYear;
    if (!restoredCancelledFrame || firstDiffusiveSteps == 0U || firstDiffusiveSteps != cancelledSteps ||
        firstDiffusiveSteps >= firstInlineSteps || firstInlineSteps != queuedStepCount ||
        diffusiveWorld.completedSimulationSteps != firstDiffusiveSteps ||
        diffusiveWorld.elapsedSimulationSeconds != startYears * secondsPerJulianYear + firstDiffusiveSteps * secondsPerStep ||
        diffusiveWorld.pendingOrbitalWarpSeconds != requestedSeconds - firstDiffusiveSteps * secondsPerStep ||
        !diffusiveWorld.isPendingOrbitalWarpGeological) {
        std::fprintf(stderr, "[test-gpu] #140 GPU work budget: rollback=%d cancelled=%u diffusive=%u inline=%u pending=%.0f y\n",
            restoredCancelledFrame, cancelledSteps, firstDiffusiveSteps, firstInlineSteps,
            diffusiveWorld.pendingOrbitalWarpSeconds / secondsPerJulianYear);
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
        if (dispatchWarpFrame(device, controlEngine, controlWorld, 1U, false) != 1U) {
            std::fprintf(stderr, "[test-gpu] #140 single-step warp control failed\n");
            return false;
        }
    }

    std::vector<engine::gpu::GpuPlanetCellState> diffusivePlanet, controlPlanet;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> diffusiveMantle, controlMantle;
    const bool bitIdentical = diffusiveEngine.downloadActivePlanetAndMantleStates(diffusivePlanet, diffusiveMantle) &&
        controlEngine.downloadActivePlanetAndMantleStates(controlPlanet, controlMantle) &&
        haveSameState(diffusivePlanet, controlPlanet) && haveSameState(diffusiveMantle, controlMantle);
    const bool completed = diffusiveWorld.completedSimulationSteps == queuedStepCount &&
        diffusiveWorld.elapsedSimulationSeconds == (startYears + queuedStepCount * canonicalStepYears) * secondsPerJulianYear &&
        diffusiveWorld.pendingOrbitalWarpSeconds == 0.0 && !diffusiveWorld.isPendingOrbitalWarpGeological && bitIdentical;
    std::printf("[test-gpu] #140 work budget: %s | first-frame steps diffusion=%u inline=%u | rollback=1 planetAndMantleBitExact=%d\n",
        completed ? "PASS" : "FAIL", firstDiffusiveSteps, firstInlineSteps, bitIdentical);
    return completed && verifyPauseWithContinuousBacklog(device, diffusiveEngine, diffusiveWorld, desktopStepLimit);
}

} // namespace derivean::application::test
