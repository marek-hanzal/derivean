#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame/fn/RecordSimulationAndCaptureTelemetry.hpp"
#include "runner/fn/SubmitSimulationFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/time/fn/CancelOrbitalTimeWarp.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

constexpr double kMacroGuardIntervalSeconds = 21600.0;

bool executeSingleRadiativeTimeJumpAttempt(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds,
    bool& acceptedOut
) {
    acceptedOut = false;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    acceptedOut = simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, jumpDeltaSeconds);
    submitSimulationFrame(commandBuffer, simulationEngine);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return true;
}

bool verifyAllowedTracerFreeAndRollbackCases(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState worldState = createReviewerMacroGuardWorld(false, true, 0.0);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    bool jumpAccepted = false;
    const bool jumpSubmitted = executeSingleRadiativeTimeJumpAttempt(
        graphicsDevice, simulationEngine, worldState, kMacroGuardIntervalSeconds, jumpAccepted
    );
    const bool jumpSynced = jumpSubmitted && simulationEngine.syncCurrentPlanetStateBlocking(worldState);

    engine::world::queueOrbitalTimeWarpDuration(worldState, kMacroGuardIntervalSeconds);
    SDL_GPUCommandBuffer* warpCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    std::uint32_t warpSteps = 0U;
    if (warpCommands != nullptr) {
        warpSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(warpCommands, worldState, 32U);
        submitSimulationFrame(warpCommands, simulationEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const bool warpSynced = simulationEngine.syncCurrentPlanetStateBlocking(worldState);

    // Stage pending tracer via reset, verify macro jump blocks on staged state, then roll back via null fence.
    worldState.initialPlanetState.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[0U] = 0.01;
    worldState.initialPlanetState.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[0U] = 6000.0;
    worldState.requiresGpuPlanetReset = true;
    SDL_GPUCommandBuffer* rollbackCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    bool blockedAfterStagedReset = false;
    if (rollbackCommands != nullptr) {
        const bool jumpAfterStagedReset =
            simulationEngine.dispatchRadiativeTimeJump(rollbackCommands, worldState, kMacroGuardIntervalSeconds);
        blockedAfterStagedReset = !jumpAfterStagedReset && simulationEngine.hasActiveAirborneOrPendingAtmosphereTracer();
        SDL_CancelGPUCommandBuffer(rollbackCommands);
        simulationEngine.trackSubmittedFence(nullptr);
    }
    const bool rollbackRestoredTracerFree =
        blockedAfterStagedReset && !simulationEngine.hasActiveAirborneOrPendingAtmosphereTracer() &&
        worldState.requiresGpuPlanetReset && worldState.pendingRadiativeTimeJumpSeconds == 0.0;

    simulationEngine.shutdown();
    return jumpAccepted && jumpSynced && warpSteps > 0U && warpSynced &&
           !engine::world::hasActiveOrbitalTimeWarpWork(worldState) &&
           std::abs(worldState.elapsedSimulationSeconds - 2.0 * kMacroGuardIntervalSeconds) < 1.0e-9 &&
           std::abs(worldState.currentPlanetState.elapsedTimeSeconds - 2.0 * kMacroGuardIntervalSeconds) < 1.0e-9 &&
           rollbackRestoredTracerFree;
}

bool verifyAllowedPostRemovalCase(const render::device::GraphicsDevice& graphicsDevice) {
    // Rapid removal (tau = 1 s, substep / tau >> 17) fully retires airborne tracer during a dynamic step;
    // after blocking readback confirms zero airborne/pending mass, macro radiative jump succeeds cleanly.
    engine::world::SimulationWorldState postRemovalWorld = createReviewerMacroGuardWorld(true, true, 1.0);
    render::simulation::GpuSimulationEngine postRemovalEngine;
    if (!postRemovalEngine.initialize(graphicsDevice, postRemovalWorld)) {
        return false;
    }
    bool earlyJumpAccepted = true;
    const bool earlyJumpSubmitted = executeSingleRadiativeTimeJumpAttempt(
        graphicsDevice, postRemovalEngine, postRemovalWorld, kMacroGuardIntervalSeconds, earlyJumpAccepted
    );
    postRemovalWorld.pendingRadiativeTimeJumpSeconds = 0.0;

    const bool clearedAirborneTracer =
        earlyJumpSubmitted && !earlyJumpAccepted &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, postRemovalEngine, postRemovalWorld, 1, 1800.0) &&
        postRemovalWorld.latestPlanetDiagnostics.totalUpperAtmosphereSuspendedTracerMassKilograms == 0.0 &&
        postRemovalWorld.latestPlanetDiagnostics.totalUpperAtmosphereRemovedTracerMassKilograms > 0.0 &&
        !postRemovalEngine.hasActiveAirborneOrPendingAtmosphereTracer();
    const bool postRemovalJumpSucceeded =
        clearedAirborneTracer &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, postRemovalEngine, postRemovalWorld, 1, kMacroGuardIntervalSeconds) &&
        std::abs(postRemovalWorld.currentPlanetState.elapsedTimeSeconds - (1800.0 + kMacroGuardIntervalSeconds)) < 1.0e-9;
    postRemovalEngine.shutdown();
    return postRemovalJumpSucceeded;
}

bool verifyAllowedColumnOnlyCase(const render::device::GraphicsDevice& graphicsDevice) {
    // Column-only mode (enableAtmosphericDynamics == false) permits macro jump with active airborne plume.
    engine::world::SimulationWorldState columnOnlyWorld = createReviewerMacroGuardWorld(true, false, 86400.0);
    render::simulation::GpuSimulationEngine columnOnlyEngine;
    if (!columnOnlyEngine.initialize(graphicsDevice, columnOnlyWorld)) {
        return false;
    }
    const bool columnOnlyJumpSucceeded =
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, columnOnlyEngine, columnOnlyWorld, 1, kMacroGuardIntervalSeconds) &&
        std::abs(columnOnlyWorld.currentPlanetState.elapsedTimeSeconds - kMacroGuardIntervalSeconds) < 1.0e-9 &&
        columnOnlyWorld.latestPlanetDiagnostics.totalUpperAtmosphereRemovedTracerMassKilograms > 0.0 &&
        std::abs(columnOnlyWorld.latestPlanetDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-10;
    columnOnlyEngine.shutdown();
    return columnOnlyJumpSucceeded;
}

} // namespace

bool verifyAtmosphereTracerMacroGuard(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState plumeWorld = createReviewerMacroGuardWorld(true, true, 0.0);
    render::simulation::GpuSimulationEngine plumeEngine;
    if (!plumeEngine.initialize(graphicsDevice, plumeWorld)) {
        return false;
    }
    FourBufferGpuSnapshot initialSnapshot{};
    if (!downloadAllFourPlanetBuffers(plumeEngine, initialSnapshot)) {
        plumeEngine.shutdown();
        return false;
    }
    const double initialCentroidRadians = computeUpperPlumeEastwardCentroidRadians(plumeWorld);

    // 1. Production dispatchRadiativeTimeJump (+21600 s) MUST reject cleanly with zero GPU mutation or clock advance.
    bool radiativeJumpAccepted = true;
    const bool radiativeJumpAttempted = executeSingleRadiativeTimeJumpAttempt(
        graphicsDevice, plumeEngine, plumeWorld, kMacroGuardIntervalSeconds, radiativeJumpAccepted
    );
    FourBufferGpuSnapshot afterRejectedJumpSnapshot{};
    const bool radiativeJumpRejectedCleanly =
        radiativeJumpAttempted && !radiativeJumpAccepted &&
        plumeEngine.hasActiveAirborneOrPendingAtmosphereTracer() &&
        plumeWorld.elapsedSimulationSeconds == 0.0 && plumeWorld.completedSimulationSteps == 0ULL &&
        std::abs(plumeWorld.pendingRadiativeTimeJumpSeconds - kMacroGuardIntervalSeconds) < 1.0e-9 &&
        plumeEngine.syncCurrentPlanetStateBlocking(plumeWorld) &&
        plumeWorld.currentPlanetState.elapsedTimeSeconds == 0.0 &&
        downloadAllFourPlanetBuffers(plumeEngine, afterRejectedJumpSnapshot) &&
        snapshotsBitIdentical(initialSnapshot, afterRejectedJumpSnapshot);
    plumeWorld.pendingRadiativeTimeJumpSeconds = 0.0;

    // 2. Desktop orbital time-warp path (+21600 s) MUST leave warp unconsumed, confirmed time 0, and buffers bit-exact.
    engine::world::queueOrbitalTimeWarpDuration(plumeWorld, kMacroGuardIntervalSeconds);
    SDL_GPUCommandBuffer* desktopWarpCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (desktopWarpCommands != nullptr) {
        application::frame::recordSimulationAndCaptureTelemetry(
            desktopWarpCommands, plumeEngine, plumeWorld, 16.0f / 9.0f, {0.5f, 0.5f}, 60.0, 1.0, false
        );
        submitSimulationFrame(desktopWarpCommands, plumeEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    SDL_GPUCommandBuffer* directWarpCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    std::uint32_t directWarpExecutedSteps = 1U;
    if (directWarpCommands != nullptr) {
        directWarpExecutedSteps = plumeEngine.dispatchOrbitalTimeWarpBudget(directWarpCommands, plumeWorld, 32U);
        submitSimulationFrame(directWarpCommands, plumeEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    FourBufferGpuSnapshot afterRejectedWarpSnapshot{};
    const bool orbitalWarpRejectedCleanly =
        directWarpExecutedSteps == 0U &&
        plumeWorld.elapsedSimulationSeconds == 0.0 && plumeWorld.completedSimulationSteps == 0ULL &&
        engine::world::hasActiveOrbitalTimeWarpWork(plumeWorld) &&
        std::abs(engine::world::remainingOrbitalTimeJumpSeconds(plumeWorld) - kMacroGuardIntervalSeconds) < 1.0e-9 &&
        downloadAllFourPlanetBuffers(plumeEngine, afterRejectedWarpSnapshot) &&
        snapshotsBitIdentical(initialSnapshot, afterRejectedWarpSnapshot);
    engine::world::cancelOrbitalTimeWarp(plumeWorld);

    // 3. 6 x 3600 s dynamic wind+tracer steps on the exact same engine confirm eastward transport (~+0.2028 rad).
    const bool dynamicEvolved =
        radiativeJumpRejectedCleanly && orbitalWarpRejectedCleanly &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, plumeEngine, plumeWorld, 6, 3600.0);
    plumeEngine.shutdown();

    const double eastwardShiftRadians = computeUpperPlumeEastwardCentroidRadians(plumeWorld) - initialCentroidRadians;
    const auto& dynamicDiagnostics = plumeWorld.latestPlanetDiagnostics;
    const bool dynamicAdvectionValid =
        dynamicEvolved &&
        std::abs(plumeWorld.currentPlanetState.elapsedTimeSeconds - kMacroGuardIntervalSeconds) < 1.0e-9 &&
        plumeWorld.completedSimulationSteps == 6ULL &&
        eastwardShiftRadians > 0.18 && eastwardShiftRadians < 0.23 &&
        std::abs(dynamicDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-8 &&
        std::abs(dynamicDiagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-8;

    const bool allowedTracerFreePassed = verifyAllowedTracerFreeAndRollbackCases(graphicsDevice);
    const bool allowedPostRemovalPassed = verifyAllowedPostRemovalCase(graphicsDevice);
    const bool allowedColumnOnlyPassed = verifyAllowedColumnOnlyCase(graphicsDevice);
    const bool passed =
        radiativeJumpRejectedCleanly && orbitalWarpRejectedCleanly && dynamicAdvectionValid &&
        allowedTracerFreePassed && allowedPostRemovalPassed && allowedColumnOnlyPassed;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (macro airborne guard seed 38591): jumpRejected=%d warpRejected=%d "
            "dynamicValid=%d shift=%+.6f rad massDrift=%.2e tracerFree=%d postRemoval=%d columnOnly=%d\n",
            radiativeJumpRejectedCleanly ? 1 : 0, orbitalWarpRejectedCleanly ? 1 : 0, dynamicAdvectionValid ? 1 : 0,
            eastwardShiftRadians, dynamicDiagnostics.relativeAtmosphereTracerMassDrift,
            allowedTracerFreePassed ? 1 : 0, allowedPostRemovalPassed ? 1 : 0, allowedColumnOnlyPassed ? 1 : 0
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] macro airborne guard (seed 38591, +21600 s): jumpRejected=1 warpHeld=1 "
        "dynamicShift=%+.6f rad massDrift=%+.2e tracerFreeAllowed=1 postRemovalAllowed=1 columnOnlyAllowed=1\n",
        eastwardShiftRadians, dynamicDiagnostics.relativeAtmosphereTracerMassDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
