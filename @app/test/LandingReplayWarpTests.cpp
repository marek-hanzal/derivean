#include "GpuContractTests.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

using engine::camera::ViewMode;
using engine::world::SimulationWorldState;
using render::device::GraphicsDevice;
using render::simulation::GpuSimulationEngine;

enum class ReplayInterruption { None, Warp, WarpWithRedirect };

bool dispatchReplayFrame(
    const GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& simulationEngine,
    SimulationWorldState& worldState,
    double liveStepSeconds = 0.0,
    bool cancelSubmission = false
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#213 acquire frame): %s\n", SDL_GetError());
        return false;
    }

    if (!simulationEngine.beginFrameSubmission(commandBuffer, worldState)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#213 prepare frame): %s\n", SDL_GetError());
        SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
        return false;
    }
    if (engine::world::hasActiveOrbitalTimeWarpWork(worldState)) {
        simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, 0.0, 32U);
    }
    if (liveStepSeconds > 0.0) {
        engine::world::advanceWorldSimulationClock(worldState, liveStepSeconds);
        ++worldState.completedSimulationSteps;
    }
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, liveStepSeconds, {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false
    );
    if (cancelSubmission) {
        const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
        return cancelled;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (fence == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#213 submit frame): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return true;
}

bool verifyReplayArrival(const GraphicsDevice& graphicsDevice, ReplayInterruption interruption) {
    using namespace engine::world;
    using namespace simulation::math;
    constexpr int replayStepCount = 12;
    constexpr double jumpSeconds = 86'400.0;
    auto worldState = createInitialSimulationWorld(42ULL);
    GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    simulationEngine.setReplayStepBudgetPerFrame(1U);
    const auto originalDirection = worldState.surfaceAnchor.anchorDirection;
    const auto detourDirection = scaleVector(originalDirection, -1.0);
    const auto redirectedDirection = worldState.surfaceAnchor.eastAxis;
    landAtPlanetDirection(worldState, detourDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (worldState.activeViewMode != ViewMode::SurfaceVoxels) {
        std::fprintf(stderr, "[test-gpu] FAILED (#213 setup): detour landing did not commit\n");
        return false;
    }
    for (int stepIndex = 0; stepIndex < replayStepCount; ++stepIndex) {
        if (!dispatchReplayFrame(graphicsDevice, simulationEngine, worldState, kCanonicalMicroStepSeconds)) {
            return false;
        }
    }

    worldState.isSimulationPaused = true;
    landAtPlanetDirection(worldState, originalDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (!dispatchReplayFrame(graphicsDevice, simulationEngine, worldState)) {
        return false;
    }
    const double progressBeforeWarp = worldState.pendingSurfaceTransition.replayProgressFraction;
    if (!simulationEngine.isSurfaceTransitionInProgress() || worldState.activeViewMode != ViewMode::OrbitalGlobe ||
        progressBeforeWarp != 1.0 / replayStepCount) {
        std::fprintf(stderr, "[test-gpu] FAILED (#213 setup): expected one replayed tick, progress=%.6f\n",
                     progressBeforeWarp);
        return false;
    }

    const auto clockBeforeWarp = readWorldSimulationClock(worldState);
    const auto epochBeforeWarp = worldState.orbitalMacroEpoch;
    const bool warpsDuringReplay = interruption != ReplayInterruption::None;
    if (warpsDuringReplay) {
        queueOrbitalTimeWarpDuration(worldState, jumpSeconds);
        if (interruption == ReplayInterruption::Warp) {
            if (!dispatchReplayFrame(graphicsDevice, simulationEngine, worldState, 0.0, true)) {
                return false;
            }
            simulationEngine.preparePendingSurfaceTransition(worldState);
            if (!simulationEngine.isSurfaceTransitionInProgress() ||
                worldState.pendingSurfaceTransition.replayProgressFraction != progressBeforeWarp ||
                worldState.orbitalMacroEpoch != epochBeforeWarp ||
                !simulation::time::areSimulationClocksEqual(readWorldSimulationClock(worldState), clockBeforeWarp)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#213): cancelled jump changed the active replay\n");
                return false;
            }
        }
        if (!dispatchReplayFrame(graphicsDevice, simulationEngine, worldState)) {
            return false;
        }
        if (worldState.orbitalMacroEpoch == epochBeforeWarp ||
            worldState.activeSurfaceBufferMacroEpoch == worldState.orbitalMacroEpoch) {
            std::fprintf(stderr, "[test-gpu] FAILED (#213 setup): committed jump did not supersede the replay epoch\n");
            return false;
        }
    }
    const bool redirectsLanding = interruption == ReplayInterruption::WarpWithRedirect;
    if (redirectsLanding) {
        landAtPlanetDirection(worldState, redirectedDirection);
    }

    for (int frameIndex = 0; frameIndex < 24 && worldState.activeViewMode != ViewMode::SurfaceVoxels; ++frameIndex) {
        simulationEngine.preparePendingSurfaceTransition(worldState);
        if (!dispatchReplayFrame(graphicsDevice, simulationEngine, worldState)) {
            return false;
        }
    }
    const auto report = buildFrameDiagnosticReport(
        worldState, simulationEngine.latestProbeResult(), 1.0f, 0.5f, 0.5f, 60.0
    );
    const auto expectedDirection = redirectsLanding ? redirectedDirection : originalDirection;
    const auto arrivalClock = readWorldSimulationClock(worldState);
    const double elapsedSeconds = simulation::time::computeSimulationClockDifferenceSeconds(arrivalClock, clockBeforeWarp);
    const double landingOffsetMeters = worldState.planetConfiguration.planetRadiusMeters *
        computeVectorLength(subtractVectors(worldState.surfaceAnchor.anchorDirection, expectedDirection));
    const bool planetSnapshotIsCurrent = !warpsDuringReplay ||
        simulation::time::areSimulationClocksEqual(worldState.lastSynchronizedPlanetClock, arrivalClock);
    // Allow time conversion roundoff while distinguishing a lost tick or orbital quantum.
    constexpr double clockToleranceSeconds = 1.0e-8;
    const bool passed =
        worldState.activeViewMode == ViewMode::SurfaceVoxels && !simulationEngine.isSurfaceTransitionInProgress() &&
        !report.isLandingTransitionInProgress && report.landingTransitionProgressFraction == 1.0 &&
        planetSnapshotIsCurrent && worldState.activeSurfaceBufferMacroEpoch == worldState.orbitalMacroEpoch &&
        worldState.latestSurfaceProbeResult.patchValidFlag > 0.5f &&
        worldState.latestSurfaceProbeResult.probeAnchorGeneration == worldState.surfaceAnchorGeneration &&
        landingOffsetMeters < 1.0 &&
        std::abs(elapsedSeconds - (warpsDuringReplay ? jumpSeconds : 0.0)) < clockToleranceSeconds;
    std::printf(
        "[test-gpu] #213 %s: %s, surface=%d, replay=%d, HUD=%d (%.1f%%), elapsed=%.6f s\n",
        redirectsLanding ? "warp with redirect" : warpsDuringReplay ? "warp during replay" : "no-warp control",
        passed ? "PASS" : "FAIL",
        worldState.activeViewMode == ViewMode::SurfaceVoxels,
        simulationEngine.isSurfaceTransitionInProgress(),
        report.isLandingTransitionInProgress,
        report.landingTransitionProgressFraction * 100.0,
        elapsedSeconds
    );
    return passed;
}

} // namespace

bool verifyLandingReplayAcrossOrbitalWarp(const GraphicsDevice& graphicsDevice) {
    const bool controlPassed = verifyReplayArrival(graphicsDevice, ReplayInterruption::None);
    const bool warpPassed = verifyReplayArrival(graphicsDevice, ReplayInterruption::Warp);
    const bool redirectPassed = verifyReplayArrival(graphicsDevice, ReplayInterruption::WarpWithRedirect);
    return controlPassed && warpPassed && redirectPassed;
}

} // namespace derivean::application::test
