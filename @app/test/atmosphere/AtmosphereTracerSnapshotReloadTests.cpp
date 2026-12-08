#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/SubmitSimulationFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

engine::world::SimulationWorldState cloneReloadedWorldState(
    const AtmosphereWorldOptions& options,
    const engine::world::SimulationWorldState& sourceWorld
) {
    engine::world::SimulationWorldState reloadedWorld = createAtmosphereContractWorld(options);
    reloadedWorld.initialPlanetState = sourceWorld.currentPlanetState;
    reloadedWorld.currentPlanetState = sourceWorld.currentPlanetState;
    reloadedWorld.elapsedSimulationClock = sourceWorld.currentPlanetState.elapsedSimulationClock;
    reloadedWorld.elapsedSimulationSeconds = sourceWorld.currentPlanetState.elapsedTimeSeconds;
    reloadedWorld.lastSynchronizedPlanetClock = sourceWorld.lastSynchronizedPlanetClock;
    reloadedWorld.lastSyncedPlanetTimeSeconds = sourceWorld.lastSyncedPlanetTimeSeconds;
    reloadedWorld.completedSimulationSteps = sourceWorld.currentPlanetState.completedStepCount;
    reloadedWorld.latestPlanetDiagnostics = sourceWorld.latestPlanetDiagnostics;
    return reloadedWorld;
}

bool verifyAirborneMacroJumpRejectedWithoutMutation(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    const FourBufferGpuSnapshot& expectedUnchangedSnapshot,
    double jumpDeltaSeconds
) {
    const auto clockBefore = engine::world::readWorldSimulationClock(worldState);
    const std::uint64_t stepCountBefore = worldState.completedSimulationSteps;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    const bool accepted = simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, jumpDeltaSeconds);
    submitSimulationFrame(commandBuffer, simulationEngine);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    FourBufferGpuSnapshot snapshotAfter{};
    const bool unchanged =
        !accepted &&
        simulationEngine.hasActiveAirborneOrPendingAtmosphereTracer() &&
        simulation::time::areSimulationClocksEqual(clockBefore, engine::world::readWorldSimulationClock(worldState)) &&
        worldState.completedSimulationSteps == stepCountBefore &&
        std::abs(worldState.pendingRadiativeTimeJumpSeconds - jumpDeltaSeconds) < 1.0e-9 &&
        downloadAllFourPlanetBuffers(simulationEngine, snapshotAfter) &&
        snapshotsBitIdentical(expectedUnchangedSnapshot, snapshotAfter);
    worldState.pendingRadiativeTimeJumpSeconds = 0.0;
    return unchanged;
}

} // namespace

bool verifyAtmosphereTracerSnapshotReload(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3859ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 330.0;
    options.referenceFluidDepthMeters = 25.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;

    // Stage 1: Zero-tracer geological radiative jump (+1 y) + valid zero-tracer reload jump parity (+30 d).
    engine::world::SimulationWorldState geologicalWorld = createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationEngine geologicalEngine;
    if (!geologicalEngine.initialize(graphicsDevice, geologicalWorld) ||
        !advanceRadiativeTimeJumpsAndSync(graphicsDevice, geologicalEngine, geologicalWorld, 1, julianYearSeconds)) {
        geologicalEngine.shutdown();
        return false;
    }

    engine::world::SimulationWorldState reloadedGeologicalWorld = cloneReloadedWorldState(options, geologicalWorld);
    render::simulation::GpuSimulationEngine reloadedGeologicalEngine;
    FourBufferGpuSnapshot geologicalAfterJump{};
    FourBufferGpuSnapshot reloadedGeologicalAfterJump{};
    const bool zeroTracerJumpReloadExact =
        reloadedGeologicalEngine.initialize(graphicsDevice, reloadedGeologicalWorld) &&
        !geologicalEngine.hasActiveAirborneOrPendingAtmosphereTracer() &&
        !reloadedGeologicalEngine.hasActiveAirborneOrPendingAtmosphereTracer() &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, geologicalEngine, geologicalWorld, 1, 30.0 * 86400.0) &&
        advanceRadiativeTimeJumpsAndSync(
            graphicsDevice, reloadedGeologicalEngine, reloadedGeologicalWorld, 1, 30.0 * 86400.0
        ) &&
        downloadAllFourPlanetBuffers(geologicalEngine, geologicalAfterJump) &&
        downloadAllFourPlanetBuffers(reloadedGeologicalEngine, reloadedGeologicalAfterJump) &&
        snapshotsBitIdentical(geologicalAfterJump, reloadedGeologicalAfterJump);
    geologicalEngine.shutdown();
    reloadedGeologicalEngine.shutdown();
    if (!zeroTracerJumpReloadExact) {
        std::fprintf(stderr, "[test-atmosphere-tracer] FAILED (zero-tracer jump reload parity)\n");
        return false;
    }

    // Stage 2: Inject #362 volcanic plume onto post-jump state and run dynamic CFL spin-up (+16 h).
    engine::world::SimulationWorldState primaryWorld = cloneReloadedWorldState(options, geologicalWorld);
    seedLocalizedEruptionPlume(primaryWorld);

    render::simulation::GpuSimulationEngine primaryEngine;
    if (!primaryEngine.initialize(graphicsDevice, primaryWorld) ||
        !advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, primaryEngine, primaryWorld, 4, 14400.0)) {
        primaryEngine.shutdown();
        return false;
    }

    FourBufferGpuSnapshot capturedPrimarySnapshot{};
    if (!downloadAllFourPlanetBuffers(primaryEngine, capturedPrimarySnapshot)) {
        primaryEngine.shutdown();
        return false;
    }

    // Stage 3: Load captured airborne-plume PlanetState snapshot into a fresh world + engine.
    engine::world::SimulationWorldState reloadedWorld = cloneReloadedWorldState(options, primaryWorld);
    render::simulation::GpuSimulationEngine reloadedEngine;
    if (!reloadedEngine.initialize(graphicsDevice, reloadedWorld)) {
        primaryEngine.shutdown();
        return false;
    }

    FourBufferGpuSnapshot immediatelyReloadedSnapshot{};
    const bool immediateReloadExact =
        downloadAllFourPlanetBuffers(reloadedEngine, immediatelyReloadedSnapshot) &&
        snapshotsBitIdentical(capturedPrimarySnapshot, immediatelyReloadedSnapshot) &&
        simulation::time::areSimulationClocksEqual(
            engine::world::readWorldSimulationClock(primaryWorld),
            engine::world::readWorldSimulationClock(reloadedWorld)
        ) &&
        primaryWorld.completedSimulationSteps == reloadedWorld.completedSimulationSteps;

    // Stage 4: Macro radiative jump (+30 d) MUST be rejected while the plume remains airborne (zero mutation),
    // and continued dynamic wind+tracer advection (+8 h) MUST stay bit-exact across original and reloaded engines.
    const bool airborneJumpRejectedOnBoth =
        immediateReloadExact &&
        verifyAirborneMacroJumpRejectedWithoutMutation(
            graphicsDevice, primaryEngine, primaryWorld, capturedPrimarySnapshot, 30.0 * 86400.0
        ) &&
        verifyAirborneMacroJumpRejectedWithoutMutation(
            graphicsDevice, reloadedEngine, reloadedWorld, immediatelyReloadedSnapshot, 30.0 * 86400.0
        );

    const bool continuedDynamicEvolved =
        airborneJumpRejectedOnBoth &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, primaryEngine, primaryWorld, 2, 14400.0) &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, reloadedEngine, reloadedWorld, 2, 14400.0);

    FourBufferGpuSnapshot finalPrimarySnapshot{};
    FourBufferGpuSnapshot finalReloadedSnapshot{};
    const bool continuedExact =
        continuedDynamicEvolved &&
        downloadAllFourPlanetBuffers(primaryEngine, finalPrimarySnapshot) &&
        downloadAllFourPlanetBuffers(reloadedEngine, finalReloadedSnapshot) &&
        snapshotsBitIdentical(finalPrimarySnapshot, finalReloadedSnapshot) &&
        std::abs(reloadedWorld.latestPlanetDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-8 &&
        std::abs(reloadedWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-8;
    primaryEngine.shutdown();
    reloadedEngine.shutdown();

    if (!immediateReloadExact || !airborneJumpRejectedOnBoth || !continuedExact) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (jump->spinup->reload): immediateBitExact=%d airborneJumpRejected=%d "
            "continuedDynamicBitExact=%d tracerDrift=%.2e energyDrift=%.2e\n",
            immediateReloadExact ? 1 : 0,
            airborneJumpRejectedOnBoth ? 1 : 0,
            continuedExact ? 1 : 0,
            reloadedWorld.latestPlanetDiagnostics.relativeAtmosphereTracerMassDrift,
            reloadedWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] jump->spinup->reload: zeroTracerJumpReload=bitExact airborneJumpRejected=1 "
        "all4Buffers(immediate/continuedDynamic)=bitExact/bitExact tracerDrift=%+.2e energyDrift=%+.2e\n",
        reloadedWorld.latestPlanetDiagnostics.relativeAtmosphereTracerMassDrift,
        reloadedWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
