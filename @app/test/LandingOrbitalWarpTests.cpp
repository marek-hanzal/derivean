// Cohesive GPU landing transition tests for authoritative surface control, world reset, and orbital warp cancellation (429 lines).
#include "GpuContractTests.hpp"
#include "LandingResetTests.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/fn/ComputePlayerMapPose.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "math/type/Vector3Double.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdio>
#include <optional>

namespace derivean::application::test {
namespace {

using engine::camera::ViewMode;
using engine::world::SimulationWorldState;
using render::device::GraphicsDevice;
using render::simulation::GpuSimulationEngine;

std::optional<std::uint32_t> dispatchOrbitalFrame(
    const GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& simulationEngine,
    SimulationWorldState& worldState,
    double frameDeltaSeconds
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#214 acquire warp command): %s\n", SDL_GetError());
        return std::nullopt;
    }
    const auto recordedSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(
        commandBuffer, worldState, frameDeltaSeconds, 1U
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (fence == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#214 submit warp command): %s\n", SDL_GetError());
        return std::nullopt;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return recordedSteps;
}

bool verifyQuietOrbitAfterLanding(
    const GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& simulationEngine,
    SimulationWorldState& worldState,
    const simulation::time::SimulationClock& clockBeforeLanding,
    std::uint64_t macroEpochBeforeLanding,
    const char* landingDescription
) {
    using namespace engine::world;
    if (worldState.activeViewMode != ViewMode::SurfaceVoxels) {
        std::fprintf(stderr, "[test-gpu] FAILED (#214 %s): landing did not commit\n", landingDescription);
        return false;
    }
    const bool schedulerCleared =
        worldState.pendingOrbitalWarpSeconds == 0.0 &&
        worldState.pendingContinuousOrbitalWarpSeconds == 0.0 &&
        worldState.orbitalWarpRateSecondsPerRealSecond == 0.0 &&
        !worldState.isPendingOrbitalWarpGeological;

    switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
    const auto resumedSteps = dispatchOrbitalFrame(graphicsDevice, simulationEngine, worldState, 0.1);
    const bool planetTimeUnchanged =
        worldState.orbitalMacroEpoch == macroEpochBeforeLanding &&
        simulation::time::areSimulationClocksEqual(clockBeforeLanding, readWorldSimulationClock(worldState));
    if (!schedulerCleared || hasActiveOrbitalTimeWarpWork(worldState) || resumedSteps != 0U || !planetTimeUnchanged) {
        std::fprintf(stderr,
            "[test-gpu] FAILED (#214 %s): schedulerCleared=%d resumedSteps=%u clockUnchanged=%d\n",
            landingDescription, schedulerCleared, resumedSteps.value_or(0U), planetTimeUnchanged);
        return false;
    }
    return true;
}

bool confirmLandingCancelsWarp(
    const GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& simulationEngine,
    SimulationWorldState& worldState,
    const simulation::math::Vector3Double& landingDirection,
    const char* landingDescription
) {
    const auto clockBeforeLanding = engine::world::readWorldSimulationClock(worldState);
    const auto macroEpochBeforeLanding = worldState.orbitalMacroEpoch;
    engine::world::landAtPlanetDirection(worldState, landingDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    return verifyQuietOrbitAfterLanding(
        graphicsDevice, simulationEngine, worldState, clockBeforeLanding, macroEpochBeforeLanding, landingDescription
    );
}

bool dispatchLandingFrame(
    const GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& simulationEngine,
    SimulationWorldState& worldState,
    double stepSeconds,
    bool cancelSubmission
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#214 acquire landing frame): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    if (stepSeconds > 0.0) {
        engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
        ++worldState.completedSimulationSteps;
    }
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, stepSeconds, {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false
    );
    if (cancelSubmission) {
        const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
        return cancelled;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (fence == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#214 submit landing frame): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return true;
}

bool verifyDeferredLandingSurvivesFrameCancellation(
    const GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& simulationEngine,
    SimulationWorldState& worldState,
    const simulation::math::Vector3Double& landingDirection,
    double requestedWarpSeconds
) {
    using namespace engine::world;
    switchActiveViewMode(worldState, ViewMode::SurfaceVoxels);
    simulationEngine.setReplayStepBudgetPerFrame(1U);
    // Two live steps exceed the single-frame replay path on the return to the cached site.
    for (int stepIndex = 0; stepIndex < 2; ++stepIndex) {
        if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, kCanonicalMicroStepSeconds, false)) {
            return false;
        }
    }
    queueOrbitalTimeWarpDuration(worldState, requestedWarpSeconds);
    const auto clockBeforeLanding = readWorldSimulationClock(worldState);
    const auto macroEpochBeforeLanding = worldState.orbitalMacroEpoch;
    landAtPlanetDirection(worldState, landingDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);

    // Let the replay submit without an intervening prepare call, so the next open frame finalizes arrival.
    constexpr double progressAwaitingArrivalProbe = 0.99;
    constexpr int replayFrameLimit = 12;
    for (int frameIndex = 0;
         frameIndex < replayFrameLimit && simulationEngine.isSurfaceTransitionInProgress() &&
             worldState.pendingSurfaceTransition.replayProgressFraction < progressAwaitingArrivalProbe;
         ++frameIndex) {
        if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, 0.0, false)) {
            return false;
        }
    }
    if (!simulationEngine.isSurfaceTransitionInProgress() || worldState.activeViewMode != ViewMode::OrbitalGlobe ||
        worldState.pendingSurfaceTransition.replayProgressFraction != progressAwaitingArrivalProbe) {
        std::fprintf(stderr,
            "[test-gpu] FAILED (#214 setup): replay did not reach the pending arrival probe (active=%d progress=%.3f)\n",
            simulationEngine.isSurfaceTransitionInProgress(),
            worldState.pendingSurfaceTransition.replayProgressFraction);
        return false;
    }
    if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, 0.0, true)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#214 could not cancel the open landing frame): %s\n", SDL_GetError());
        return false;
    }
    return verifyQuietOrbitAfterLanding(
        graphicsDevice, simulationEngine, worldState, clockBeforeLanding, macroEpochBeforeLanding,
        "deferred arrival with cancelled frame"
    );
}

} // namespace

bool verifyLandingCancelsOrbitalWarp(const GraphicsDevice& graphicsDevice) {
    using namespace engine::world;
    constexpr double secondsPerDay = 86400.0;
    auto worldState = createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const auto initialDirection = worldState.surfaceAnchor.anchorDirection;
    const auto oppositeDirection = simulation::math::scaleVector(initialDirection, -1.0);
    queueOrbitalTimeWarpDuration(worldState, secondsPerDay);
    if (!confirmLandingCancelsWarp(graphicsDevice, simulationEngine, worldState, oppositeDirection, "new site")) {
        return false;
    }

    // A sub-quantum frame exercises the production accumulation of held geological warp credit.
    setOrbitalWarpRate(worldState, 100.0 * 365.25 * secondsPerDay);
    const auto creditedSteps = dispatchOrbitalFrame(graphicsDevice, simulationEngine, worldState, 0.0001);
    if (creditedSteps != 0U || worldState.pendingContinuousOrbitalWarpSeconds <= 0.0 ||
        !worldState.isPendingOrbitalWarpGeological) {
        std::fprintf(stderr, "[test-gpu] FAILED (#214 setup): continuous warp did not hold sub-quantum credit\n");
        return false;
    }
    if (!confirmLandingCancelsWarp(graphicsDevice, simulationEngine, worldState, oppositeDirection, "same site")) {
        return false;
    }

    queueOrbitalTimeWarpDuration(worldState, secondsPerDay);
    if (!confirmLandingCancelsWarp(graphicsDevice, simulationEngine, worldState, initialDirection, "cached return")) {
        return false;
    }
    if (!verifyDeferredLandingSurvivesFrameCancellation(
            graphicsDevice, simulationEngine, worldState, oppositeDirection, secondsPerDay)) {
        return false;
    }
    std::printf("[test-gpu] #214 landing clears orbital warp on new, same-site, cached, and cancelled-frame arrivals\n");
    return true;
}

bool verifyResetCancelsLanding(const GraphicsDevice& graphicsDevice) {
    using namespace engine::world;
    constexpr int liveStepCount = 12;
    constexpr double progressAwaitingArrivalProbe = 0.99;

    const auto verifyResetAtLandingStage = [&](bool awaitingArrivalProbe) {
        auto worldState = createInitialSimulationWorld(42ULL);
        worldState.isSimulationPaused = true;
        GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        const auto initialDirection = worldState.surfaceAnchor.anchorDirection;
        const auto oppositeDirection = simulation::math::scaleVector(initialDirection, -1.0);
        switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
        landAtPlanetDirection(worldState, oppositeDirection);
        simulationEngine.preparePendingSurfaceTransition(worldState);
        if (worldState.activeViewMode != ViewMode::SurfaceVoxels) {
            return false;
        }
        for (int stepIndex = 0; stepIndex < liveStepCount; ++stepIndex) {
            if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, kCanonicalMicroStepSeconds, false)) {
                return false;
            }
        }

        simulationEngine.setReplayStepBudgetPerFrame(1U);
        switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
        landAtPlanetDirection(worldState, initialDirection);
        simulationEngine.preparePendingSurfaceTransition(worldState);
        const int replayFrameLimit = awaitingArrivalProbe ? liveStepCount * 2 : 1;
        for (int frameIndex = 0;
             frameIndex < replayFrameLimit &&
                 worldState.pendingSurfaceTransition.replayProgressFraction < progressAwaitingArrivalProbe;
             ++frameIndex) {
            // Dispatch replay without preparing the next frame, which would consume the arrival probe.
            if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, 0.0, false)) {
                return false;
            }
        }
        const double progressBeforeReset = worldState.pendingSurfaceTransition.replayProgressFraction;
        const bool reachedStage = awaitingArrivalProbe
            ? progressBeforeReset == progressAwaitingArrivalProbe
            : progressBeforeReset > 0.0 && progressBeforeReset < progressAwaitingArrivalProbe;
        if (!reachedStage || !simulationEngine.isSurfaceTransitionInProgress() ||
            !worldState.pendingSurfaceTransition.isReplayInProgress || worldState.activeViewMode != ViewMode::OrbitalGlobe) {
            std::fprintf(stderr, "[test-gpu] FAILED (#349 setup): expected landing stage, progress=%.3f\n", progressBeforeReset);
            return false;
        }

        const auto landingIsCleared = [&] {
            const auto& landing = worldState.pendingSurfaceTransition;
            return !landing.pendingRegionSwitch && !landing.isReplayInProgress &&
                landing.replayProgressFraction == SurfaceLandingTransition{}.replayProgressFraction &&
                !landing.departingPlayerMapPose;
        };
        const auto resetIsPendingInOrbit = [&] {
            return worldState.requiresGpuPlanetReset && worldState.requiresGpuSurfaceReset &&
                worldState.activeViewMode == ViewMode::OrbitalGlobe && landingIsCleared() &&
                worldState.latestSurfaceProbeResult.probeAnchorGeneration != worldState.surfaceAnchorGeneration;
        };
        resetSimulationWorld(worldState);
        simulationEngine.preparePendingSurfaceTransition(worldState);
        const bool preparationKeptReset = resetIsPendingInOrbit();
        if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, 0.0, true)) {
            return false;
        }
        simulationEngine.preparePendingSurfaceTransition(worldState);
        const bool cancellationKeptReset = resetIsPendingInOrbit();
        if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, 0.0, false)) {
            return false;
        }
        simulationEngine.preparePendingSurfaceTransition(worldState);
        const bool resetCommittedInOrbit = !worldState.requiresGpuPlanetReset && !worldState.requiresGpuSurfaceReset &&
            worldState.activeViewMode == ViewMode::OrbitalGlobe && landingIsCleared() &&
            !simulationEngine.isSurfaceTransitionInProgress() && worldState.elapsedSimulationSeconds == 0.0 &&
            worldState.completedSimulationSteps == 0ULL &&
            worldState.latestSurfaceProbeResult.probeAnchorGeneration == worldState.surfaceAnchorGeneration;
        switchActiveViewMode(worldState, ViewMode::SurfaceVoxels);
        const bool returnedToSurface = worldState.activeViewMode == ViewMode::SurfaceVoxels;
        const bool passed = preparationKeptReset && cancellationKeptReset && resetCommittedInOrbit && returnedToSurface;
        std::printf(
            "[test-gpu] #349 %s at %.3f: reset prepared=%d cancel retried=%d committed in orbit=%d Tab returns=%d (%s)\n",
            awaitingArrivalProbe ? "awaiting probe" : "replaying", progressBeforeReset, preparationKeptReset,
            cancellationKeptReset, resetCommittedInOrbit, returnedToSurface, passed ? "PASS" : "FAIL"
        );
        return passed;
    };

    const bool resetWhileReplaying = verifyResetAtLandingStage(false);
    const bool resetWhileAwaitingProbe = verifyResetAtLandingStage(true);
    return resetWhileReplaying && resetWhileAwaitingProbe;
}

bool verifySurfaceControlWaitsForLanding(const GraphicsDevice& graphicsDevice) {
    using namespace engine::world;
    constexpr int replayStepCount = 8;
    constexpr int replayFrameLimit = replayStepCount * 2;
    constexpr double progressAwaitingArrivalProbe = 0.99;
    auto worldState = createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const auto initialDirection = worldState.surfaceAnchor.anchorDirection;
    const auto oppositeDirection = simulation::math::scaleVector(initialDirection, -1.0);
    switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
    landAtPlanetDirection(worldState, oppositeDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (worldState.activeViewMode != ViewMode::SurfaceVoxels) {
        return false;
    }
    simulationEngine.setReplayStepBudgetPerFrame(1U);
    for (int stepIndex = 0; stepIndex < replayStepCount; ++stepIndex) {
        if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, kCanonicalMicroStepSeconds, false)) {
            return false;
        }
    }
    switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
    landAtPlanetDirection(worldState, initialDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (!simulationEngine.isSurfaceTransitionInProgress() ||
        worldState.pendingSurfaceTransition.replayProgressFraction != 0.0 ||
        worldState.activeSurfaceBufferMacroEpoch != worldState.orbitalMacroEpoch) {
        std::fprintf(stderr, "[test-gpu] FAILED (#181 setup): expected a replay at step zero in the current epoch\n");
        return false;
    }

    engine::player::PlayerLocomotionCommand playerInput{};
    playerInput.forwardInput = 1.0f;
    playerInput.zoomHeld = true;
    const auto verifyTabStaysInOrbit = [&](const char* stage) {
        const auto initialPosition = worldState.cameraState.surfacePositionMeters;
        const float initialFieldOfView = worldState.playerLocomotion.currentFieldOfViewRadians;
        const auto transition = worldState.pendingSurfaceTransition;
        for (int pressIndex = 0; pressIndex < 3; ++pressIndex) {
            const auto nextMode = worldState.activeViewMode == ViewMode::SurfaceVoxels
                ? ViewMode::OrbitalGlobe
                : ViewMode::SurfaceVoxels;
            switchActiveViewMode(worldState, nextMode);
            engine::player::stepPlayerLocomotion(worldState, playerInput, kCanonicalMicroStepSeconds);
            if (worldState.activeViewMode != ViewMode::OrbitalGlobe ||
                worldState.cameraState.surfacePositionMeters != initialPosition ||
                worldState.playerLocomotion.currentFieldOfViewRadians != initialFieldOfView ||
                worldState.pendingSurfaceTransition.pendingRegionSwitch != transition.pendingRegionSwitch ||
                worldState.pendingSurfaceTransition.isReplayInProgress != transition.isReplayInProgress ||
                worldState.pendingSurfaceTransition.replayProgressFraction != transition.replayProgressFraction) {
                std::fprintf(stderr, "[test-gpu] FAILED (#181 %s): Tab exposed the unconfirmed surface or changed landing state\n", stage);
                return false;
            }
        }
        return true;
    };

    const auto arrowPositionDuringReplay = engine::player::computePlayerMapPose(worldState).positionDirection;
    if (!verifyTabStaysInOrbit("replay at zero") ||
        simulation::math::computeDotProduct(arrowPositionDuringReplay, oppositeDirection) < 0.999999999) {
        std::fprintf(stderr, "[test-gpu] #247 the arrow moved from the departing player to an unconfirmed landing\n");
        return false;
    }
    // Keep preparePendingSurfaceTransition out of this interval so it cannot consume the final arrival probe.
    for (int frameIndex = 0;
         frameIndex < replayFrameLimit && worldState.pendingSurfaceTransition.replayProgressFraction < progressAwaitingArrivalProbe;
         ++frameIndex) {
        if (!dispatchLandingFrame(graphicsDevice, simulationEngine, worldState, 0.0, false)) {
            return false;
        }
    }
    if (!simulationEngine.isSurfaceTransitionInProgress() ||
        worldState.pendingSurfaceTransition.replayProgressFraction != progressAwaitingArrivalProbe ||
        !verifyTabStaysInOrbit("awaiting arrival probe")) {
        return false;
    }
    simulationEngine.preparePendingSurfaceTransition(worldState);
    const auto arrowPositionAfterArrival = engine::player::computePlayerMapPose(worldState).positionDirection;
    if (simulation::math::computeDotProduct(arrowPositionAfterArrival, initialDirection) < 0.999999999) {
        std::fprintf(stderr, "[test-gpu] #247 the arrow did not update after publication of the arrival probe\n");
        return false;
    }
    const float fieldOfViewBeforeControl = worldState.playerLocomotion.currentFieldOfViewRadians;
    engine::player::stepPlayerLocomotion(worldState, playerInput, kCanonicalMicroStepSeconds);
    if (simulationEngine.isSurfaceTransitionInProgress() || worldState.pendingSurfaceTransition.isReplayInProgress ||
        worldState.activeViewMode != ViewMode::SurfaceVoxels ||
        worldState.latestSurfaceProbeResult.probeAnchorGeneration != worldState.surfaceAnchorGeneration ||
        worldState.playerLocomotion.currentFieldOfViewRadians >= fieldOfViewBeforeControl) {
        std::fprintf(stderr, "[test-gpu] FAILED (#181 confirmed arrival): authoritative probe did not release surface control\n");
        return false;
    }

    switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
    landAtPlanetDirection(worldState, oppositeDirection);
    if (!worldState.pendingSurfaceTransition.pendingRegionSwitch || !verifyTabStaysInOrbit("queued landing")) {
        return false;
    }
    std::printf("[test-gpu] #181 Tab keeps surface controls locked while queued, replaying, or awaiting the arrival probe\n");
    return true;
}

} // namespace derivean::application::test
