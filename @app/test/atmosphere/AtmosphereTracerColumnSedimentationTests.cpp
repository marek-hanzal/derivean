#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereTracerColumnSedimentation(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3852ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 20.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = false;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;
    options.atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = 4000.0;
    options.atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds = 20000.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    auto& initialState = worldState.initialPlanetState;
    constexpr double injectedLowerMass = 2.0;
    constexpr double injectedUpperMass = 0.5;
    constexpr double specificEnthalpy = 5.0e5;
    initialState.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter[0] = injectedLowerMass;
    initialState.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[0] =
        injectedLowerMass * specificEnthalpy;
    initialState.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[0] = injectedUpperMass;
    initialState.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[0] =
        injectedUpperMass * specificEnthalpy;
    worldState.currentPlanetState = initialState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    constexpr double stepDurationSeconds = 2000.0;
    const bool evolved =
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, simulationEngine, worldState, 2, stepDurationSeconds);
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& state = worldState.currentPlanetState;
    const double totalDurationSeconds = 2.0 * stepDurationSeconds;
    const double expectedLowerSuspended = injectedLowerMass * std::exp(-totalDurationSeconds / 4000.0);
    const double expectedUpperSuspended = injectedUpperMass * std::exp(-totalDurationSeconds / 20000.0);
    const double lowerError =
        std::abs(state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[0] - expectedLowerSuspended) /
        expectedLowerSuspended;
    const double upperError =
        std::abs(state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[0] - expectedUpperSuspended) /
        expectedUpperSuspended;
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const bool passed =
        lowerError < 1.0e-5 &&
        upperError < 1.0e-5 &&
        std::abs(diagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-12 &&
        std::abs(diagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-12;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (column-only tracer step): lowerError=%.2e upperError=%.2e "
            "massDrift=%.2e enthalpyDrift=%.2e\n",
            lowerError, upperError,
            diagnostics.relativeAtmosphereTracerMassDrift, diagnostics.relativeAtmosphereTracerEnthalpyDrift
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::atmosphere
