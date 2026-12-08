#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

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

    // Stage 1: Geological radiative jump (+1 y) establishing radiative-convective equilibrium structure.
    engine::world::SimulationWorldState geologicalWorld = createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationEngine geologicalEngine;
    if (!geologicalEngine.initialize(graphicsDevice, geologicalWorld) ||
        !advanceRadiativeTimeJumpsAndSync(graphicsDevice, geologicalEngine, geologicalWorld, 1, julianYearSeconds)) {
        geologicalEngine.shutdown();
        return false;
    }
    geologicalEngine.shutdown();

    // Stage 2: Inject #362 volcanic plume onto post-jump state and run dynamic CFL spin-up (+16 h).
    engine::world::SimulationWorldState primaryWorld = createAtmosphereContractWorld(options);
    primaryWorld.initialPlanetState = geologicalWorld.currentPlanetState;
    primaryWorld.elapsedSimulationClock = geologicalWorld.currentPlanetState.elapsedSimulationClock;
    primaryWorld.elapsedSimulationSeconds = geologicalWorld.currentPlanetState.elapsedTimeSeconds;
    primaryWorld.completedSimulationSteps = geologicalWorld.currentPlanetState.completedStepCount;
    primaryWorld.latestPlanetDiagnostics = geologicalWorld.latestPlanetDiagnostics;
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

    // Stage 3: Load captured PlanetState snapshot into a fresh SimulationWorldState + GpuSimulationEngine.
    engine::world::SimulationWorldState reloadedWorld = createAtmosphereContractWorld(options);
    reloadedWorld.initialPlanetState = primaryWorld.currentPlanetState;
    reloadedWorld.currentPlanetState = primaryWorld.currentPlanetState;
    reloadedWorld.elapsedSimulationClock = primaryWorld.currentPlanetState.elapsedSimulationClock;
    reloadedWorld.elapsedSimulationSeconds = primaryWorld.currentPlanetState.elapsedTimeSeconds;
    reloadedWorld.lastSynchronizedPlanetClock = primaryWorld.lastSynchronizedPlanetClock;
    reloadedWorld.lastSyncedPlanetTimeSeconds = primaryWorld.lastSyncedPlanetTimeSeconds;
    reloadedWorld.completedSimulationSteps = primaryWorld.currentPlanetState.completedStepCount;
    reloadedWorld.latestPlanetDiagnostics = primaryWorld.latestPlanetDiagnostics;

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

    // Stage 4: Evolve both engines identically through another dynamic window (+8 h) + radiative jump (+30 d).
    const bool continuedEvolved =
        immediateReloadExact &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, primaryEngine, primaryWorld, 2, 14400.0) &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, reloadedEngine, reloadedWorld, 2, 14400.0) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, primaryEngine, primaryWorld, 1, 30.0 * 86400.0) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, reloadedEngine, reloadedWorld, 1, 30.0 * 86400.0);

    FourBufferGpuSnapshot finalPrimarySnapshot{};
    FourBufferGpuSnapshot finalReloadedSnapshot{};
    const bool continuedExact =
        continuedEvolved &&
        downloadAllFourPlanetBuffers(primaryEngine, finalPrimarySnapshot) &&
        downloadAllFourPlanetBuffers(reloadedEngine, finalReloadedSnapshot) &&
        snapshotsBitIdentical(finalPrimarySnapshot, finalReloadedSnapshot) &&
        std::abs(reloadedWorld.latestPlanetDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-8 &&
        std::abs(reloadedWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-8;
    primaryEngine.shutdown();
    reloadedEngine.shutdown();

    if (!immediateReloadExact || !continuedExact) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (jump->spinup->reload): immediateBitExact=%d continuedBitExact=%d "
            "tracerDrift=%.2e energyDrift=%.2e\n",
            immediateReloadExact ? 1 : 0, continuedExact ? 1 : 0,
            reloadedWorld.latestPlanetDiagnostics.relativeAtmosphereTracerMassDrift,
            reloadedWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] jump->spinup->reload: all4Buffers(immediate/continued)=bitExact/bitExact "
        "tracerDrift=%+.2e energyDrift=%+.2e\n",
        reloadedWorld.latestPlanetDiagnostics.relativeAtmosphereTracerMassDrift,
        reloadedWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
