#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereTracerGasVacuumFront(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3855ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 20.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;
    options.atmosphereConfiguration.enableVerticalTracerExchange = true;
    options.atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 300.0;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 260.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    auto& initialState = worldState.initialPlanetState;
    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        if (worldState.planetGrid.cellDirections[cellIndex].coordinateY < 0.0) {
            initialState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = 0.0;
            initialState.atmosphereLowerLayerTemperatureKelvin[cellIndex] = 0.0;
            initialState.atmosphereUpperLayerTemperatureKelvin[cellIndex] = 0.0;
        }
    }

    constexpr double uniformRatio = 0.004;
    constexpr double specificEnthalpy = 7.0e5;
    simulation::planet::initializeUniformAtmosphereTracerMixingRatio(
        worldState.planetGrid, worldState.planetConfiguration,
        uniformRatio, uniformRatio, specificEnthalpy, initialState
    );
    const auto baseline = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, initialState
    );
    initialState.initialTotalAtmosphereMassKilograms = baseline.totalAtmosphereMassKilograms;
    initialState.initialTotalLowerAtmosphereThermalEnergyJoules = baseline.totalLowerAtmosphereThermalEnergyJoules;
    initialState.initialTotalUpperAtmosphereThermalEnergyJoules = baseline.totalUpperAtmosphereThermalEnergyJoules;
    initialState.initialTotalAtmosphereKineticEnergyJoules = baseline.totalAtmosphereKineticEnergyJoules;
    initialState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules =
        baseline.totalAtmosphereSurfaceGeopotentialEnergyJoules;
    worldState.currentPlanetState = initialState;
    worldState.latestPlanetDiagnostics = baseline;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const double courantLimit = options.atmosphereConfiguration.maximumAtmosphereCourantNumber;
    double maximumObservedCourant = 0.0;
    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        if (!advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, simulationEngine, worldState, 1, 1800.0)) {
            simulationEngine.shutdown();
            return false;
        }
        maximumObservedCourant = std::max(
            maximumObservedCourant, worldState.latestPlanetDiagnostics.atmosphereCourantFriedrichsLewyNumber
        );
    }
    simulationEngine.shutdown();

    double southernExpandedTracerMass = 0.0;
    const auto& state = worldState.currentPlanetState;
    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        if (worldState.planetGrid.cellDirections[cellIndex].coordinateY < 0.0) {
            southernExpandedTracerMass +=
                worldState.planetGrid.cellAreasSquareMeters[cellIndex] *
                (state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex] +
                 state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex]);
        }
    }
    const double referenceLayerMass =
        0.5 * options.atmosphereConfiguration.initialReferenceSurfacePressurePascals /
        worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const auto residuals = measureMixingRatioResiduals(
        worldState, uniformRatio, uniformRatio, specificEnthalpy, referenceLayerMass, 1.0
    );
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const bool passed =
        residuals.allFiniteNonNegative &&
        southernExpandedTracerMass > 1.0e11 &&
        maximumObservedCourant <= courantLimit + 1.0e-6 &&
        residuals.maximumLowerRatioError < 1.0e-9 &&
        residuals.maximumUpperRatioError < 1.0e-9 &&
        residuals.maximumSpecificEnthalpyError < 1.0e-5 &&
        std::abs(diagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-9 &&
        std::abs(diagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-9;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (gas-vacuum front mixing ratio): finite=%d southMass=%.3e maxCourant=%.3f "
            "ratioError=%.2e/%.2e enthalpyError=%.2e massDrift=%.2e\n",
            residuals.allFiniteNonNegative ? 1 : 0, southernExpandedTracerMass, maximumObservedCourant,
            residuals.maximumLowerRatioError, residuals.maximumUpperRatioError,
            residuals.maximumSpecificEnthalpyError, diagnostics.relativeAtmosphereTracerMassDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] gas-vacuum front (+2h, maxCourant=%.3f): southTracerMass=%.3e kg maxRatioError=%.2e/%.2e "
        "massDrift=%+.2e\n",
        maximumObservedCourant, southernExpandedTracerMass, residuals.maximumLowerRatioError,
        residuals.maximumUpperRatioError, diagnostics.relativeAtmosphereTracerMassDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
