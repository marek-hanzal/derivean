#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereEdgeFlux.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerEdgeFlux.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerLimiter.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "pipeline/type/SimulationPassIdentifier.hpp"
#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "runner/fn/SubmitSimulationFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

namespace atmosphere {

namespace {

struct AtmosphereTracerToggleScenario {
    const char* label;
    bool enablePlanetaryAtmosphere;
    bool enableAtmosphericDynamics;
    bool enableAtmosphericTracerTransport;
    bool enableRadiativeCooling;
    bool enableSolarInsolation;
};

} // namespace

bool verifyAtmosphereTracerPassPlanParity(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::pipeline;
    static_assert(
        static_cast<std::uint32_t>(SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereTracer) < 64U,
        "Atmosphere tracer pass identifiers must remain within the 64-bit CompiledSimulationGraph bitmask"
    );

    AtmosphereWorldOptions options{};
    options.randomSeed = 3861ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    constexpr std::array<AtmosphereTracerToggleScenario, 6> scenarios = {{
        {"atmosphere_disabled", false, true, true, true, true},
        {"atmosphere_column_no_tracer", true, false, false, true, true},
        {"atmosphere_column_with_tracer", true, false, true, true, true},
        {"atmosphere_dynamics_no_tracer", true, true, false, true, true},
        {"atmosphere_dynamics_with_tracer", true, true, true, true, true},
        {"atmosphere_dynamics_tracer_adiabatic", true, true, true, false, false},
    }};

    const std::uint64_t tracerEdgeBit = simulationPassIdentifierBit(SimulationPassIdentifier::PlanetAtmosphereTracerEdgeFlux);
    const std::uint64_t tracerLimiterBit = simulationPassIdentifierBit(SimulationPassIdentifier::PlanetAtmosphereTracerLimiter);
    const std::uint64_t tracerCellBit = simulationPassIdentifierBit(SimulationPassIdentifier::PlanetAtmosphereTracerCellUpdate);
    const std::uint64_t jumpTracerBit =
        simulationPassIdentifierBit(SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereTracer);

    for (const AtmosphereTracerToggleScenario& scenario : scenarios) {
        worldState.planetConfiguration.physicsToggles.enablePlanetaryAtmosphere = scenario.enablePlanetaryAtmosphere;
        worldState.planetConfiguration.atmosphereConfiguration.enableAtmosphericDynamics =
            scenario.enableAtmosphericDynamics;
        worldState.planetConfiguration.atmosphereConfiguration.enableAtmosphericTracerTransport =
            scenario.enableAtmosphericTracerTransport;
        worldState.planetConfiguration.enableRadiativeCoolingToSpace = scenario.enableRadiativeCooling;
        worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = scenario.enableSolarInsolation;

        const CompiledProductionSimulationPlan expectedPlan =
            compileProductionSimulationPlan(worldState.planetConfiguration);
        if (!expectedPlan.isValid) {
            simulationEngine.shutdown();
            return false;
        }

        const double stepDeltaSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 0.016);
        SDL_GPUCommandBuffer* stepCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(stepCommands, worldState, stepDeltaSeconds, false);
        submitSimulationFrame(stepCommands, simulationEngine);

        SDL_GPUCommandBuffer* jumpCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchRadiativeTimeJump(jumpCommands, worldState, 3600.0);
        submitSimulationFrame(jumpCommands, simulationEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        const auto& livePlan = simulationEngine.compiledExecutionPlan();
        const auto& dispatchTrace = simulationEngine.executionDispatchTrace();
        const bool expectedColumnTracerActive =
            scenario.enablePlanetaryAtmosphere && scenario.enableAtmosphericTracerTransport;
        const bool expectedHorizontalTracerActive =
            expectedColumnTracerActive && scenario.enableAtmosphericDynamics;
        const bool expectedJumpTracerActive = expectedColumnTracerActive;

        const std::uint64_t liveMask = dispatchTrace.lastPlanetStepPassMask;
        const std::uint64_t jumpMask = dispatchTrace.lastPlanetRadiativeJumpPassMask;
        const bool masksMatch =
            livePlan.isValid &&
            livePlan.toggleState == expectedPlan.toggleState &&
            liveMask == expectedPlan.planetStepGraph.activeDispatchPassIdentifierMask &&
            jumpMask == expectedPlan.planetRadiativeJumpGraph.activeDispatchPassIdentifierMask &&
            ((liveMask & tracerEdgeBit) != 0ULL) == expectedHorizontalTracerActive &&
            ((liveMask & tracerLimiterBit) != 0ULL) == expectedHorizontalTracerActive &&
            ((liveMask & tracerCellBit) != 0ULL) == expectedColumnTracerActive &&
            ((jumpMask & jumpTracerBit) != 0ULL) == expectedJumpTracerActive;
        if (!masksMatch) {
            std::fprintf(
                stderr,
                "[test-atmosphere-tracer] FAILED (Pass DAG %s): live=0x%llx/0x%llx jump=0x%llx/0x%llx\n",
                scenario.label,
                static_cast<unsigned long long>(liveMask),
                static_cast<unsigned long long>(expectedPlan.planetStepGraph.activeDispatchPassIdentifierMask),
                static_cast<unsigned long long>(jumpMask),
                static_cast<unsigned long long>(expectedPlan.planetRadiativeJumpGraph.activeDispatchPassIdentifierMask)
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    simulationEngine.shutdown();
    std::printf("[test-atmosphere-tracer] Pass DAG toggle matrix (6 combinations, 64-bit mask): PASS\n");
    return true;
}

} // namespace atmosphere

bool verifyPlanetaryAtmosphereTracer385(const render::device::GraphicsDevice& graphicsDevice) {
    const auto suiteStartTime = std::chrono::steady_clock::now();

    bool allPassed = true;
    allPassed = atmosphere::verifyAtmosphereTracerPlumeConservation(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerColumnSedimentation(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerMixingRatioConsistency(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerGasVacuumFront(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerBeerLambertAttenuation(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerDecayingJumpQuadrature(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerSnapshotReload(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerNullFenceRollback(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerRejectionRollback(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerMacroGuard(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyActiveAtmosphereTracerLiveFrameBenchmark(graphicsDevice) && allPassed;
    allPassed = atmosphere::verifyAtmosphereTracerPassPlanParity(graphicsDevice) && allPassed;
    if (!allPassed) {
        return false;
    }

    constexpr std::size_t defaultCellCount = 40962U;
    constexpr std::size_t defaultEdgeCount = 122880U;
    constexpr std::size_t slotCount = render::simulation::GpuSimulationResources::kPlanetBufferSlotCount;
    constexpr std::size_t tracerStateBytes =
        defaultCellCount * sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState) * slotCount;
    constexpr std::size_t tracerWorkBytes =
        defaultCellCount * sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState) +
        defaultEdgeCount * sizeof(engine::gpu::GpuPlanetAtmosphereTracerEdgeFlux) +
        defaultCellCount * sizeof(engine::gpu::GpuPlanetAtmosphereTracerLimiter);
    constexpr std::size_t totalEpic380Bytes =
        defaultCellCount * sizeof(engine::gpu::GpuPlanetAtmosphereCellState) * (slotCount + 1U) +
        defaultEdgeCount * sizeof(engine::gpu::GpuPlanetAtmosphereEdgeFlux) +
        tracerStateBytes + tracerWorkBytes;

    const double tracerMebibytes = static_cast<double>(tracerStateBytes + tracerWorkBytes) / (1024.0 * 1024.0);
    const double epic380Mebibytes = static_cast<double>(totalEpic380Bytes) / (1024.0 * 1024.0);
    const double elapsedSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStartTime).count();

    std::printf(
        "[test-atmosphere-tracer] PASS (#385 SCVT tracer carrier & integration in %.2f s, "
        "VRAM=+%.2f MiB, Epic #380 total=%.2f MiB)\n",
        elapsedSeconds, tracerMebibytes, epic380Mebibytes
    );
    return true;
}

bool verifyFastPlanetaryAtmosphereTracer385(const render::device::GraphicsDevice& graphicsDevice) {
    atmosphere::AtmosphereWorldOptions options{};
    options.randomSeed = 3850ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 25.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;

    engine::world::SimulationWorldState worldState = atmosphere::createAtmosphereContractWorld(options);
    simulation::planet::initializeUniformAtmosphereTracerMixingRatio(
        worldState.planetGrid, worldState.planetConfiguration, 0.001, 0.0002, 5.0e5, worldState.initialPlanetState
    );
    worldState.initialPlanetState.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter[0] = 2.0;
    worldState.initialPlanetState.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[0] = 1.0e6;
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = atmosphere::advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 1, 1800.0
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const bool passed =
        diagnostics.totalAtmosphereTracerSourceMassKilograms > 0.0 &&
        diagnostics.totalLowerAtmosphereDepositedTracerMassKilograms > 0.0 &&
        diagnostics.maximumAtmosphereTracerOpticalDepth > 0.0 &&
        std::abs(diagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-9 &&
        std::abs(diagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-9 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-fast] FAILED (#385 tracer): source=%.2e deposited=%.2e opticalDepth=%.3f tracerDrift=%.2e/%.2e energyDrift=%.2e\n",
            diagnostics.totalAtmosphereTracerSourceMassKilograms, diagnostics.totalLowerAtmosphereDepositedTracerMassKilograms,
            diagnostics.maximumAtmosphereTracerOpticalDepth, diagnostics.relativeAtmosphereTracerMassDrift,
            diagnostics.relativeAtmosphereTracerEnthalpyDrift, diagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test
