#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

void seedCrossPolarFlowAndRecomputeBaselines(
    engine::world::SimulationWorldState& worldState,
    double lowerSpeedMetersPerSecond,
    double upperSpeedMetersPerSecond,
    bool applyVerticalMassImbalance
) noexcept {
    const auto& grid = worldState.planetGrid;
    auto& initialState = worldState.initialPlanetState;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double reliefScaleMeters = applyVerticalMassImbalance ? 3000.0 : 800.0;
        initialState.bedrockElevationMeters[cellIndex] =
            reliefScaleMeters * std::max(0.0, direction.coordinateX * direction.coordinateZ);
    }
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        grid, worldState.planetConfiguration, 290.0, initialState
    );
    const double specificHeat =
        worldState.planetConfiguration.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    const double upperTemperatureKelvin = applyVerticalMassImbalance ? 250.0 : 290.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        initialState.atmosphereLowerLayerTemperatureKelvin[cellIndex] = 290.0;
        initialState.atmosphereUpperLayerTemperatureKelvin[cellIndex] = upperTemperatureKelvin;
        if (applyVerticalMassImbalance) {
            const double totalMass =
                initialState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] +
                initialState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
            const double lowerFraction = 0.5 + 0.14 * direction.coordinateY;
            initialState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = totalMass * lowerFraction;
            initialState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = totalMass * (1.0 - lowerFraction);
        }
        const double lowerMass = initialState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = initialState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        initialState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerMass * specificHeat * 290.0;
        initialState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            upperMass * specificHeat * upperTemperatureKelvin;
        initialState.atmosphereLowerLayerMomentumComponentX[cellIndex] = 0.0;
        initialState.atmosphereLowerLayerMomentumComponentY[cellIndex] =
            lowerMass * (-lowerSpeedMetersPerSecond * direction.coordinateZ);
        initialState.atmosphereLowerLayerMomentumComponentZ[cellIndex] =
            lowerMass * (lowerSpeedMetersPerSecond * direction.coordinateY);
        initialState.atmosphereUpperLayerMomentumComponentX[cellIndex] = 0.0;
        initialState.atmosphereUpperLayerMomentumComponentY[cellIndex] =
            upperMass * (-upperSpeedMetersPerSecond * direction.coordinateZ);
        initialState.atmosphereUpperLayerMomentumComponentZ[cellIndex] =
            upperMass * (upperSpeedMetersPerSecond * direction.coordinateY);
    }

    const auto baseline = simulation::planet::computePlanetDiagnostics(
        grid, worldState.planetConfiguration, initialState
    );
    initialState.initialTotalAtmosphereMassKilograms = baseline.totalAtmosphereMassKilograms;
    initialState.initialTotalLowerAtmosphereThermalEnergyJoules = baseline.totalLowerAtmosphereThermalEnergyJoules;
    initialState.initialTotalUpperAtmosphereThermalEnergyJoules = baseline.totalUpperAtmosphereThermalEnergyJoules;
    initialState.initialTotalAtmosphereKineticEnergyJoules = baseline.totalAtmosphereKineticEnergyJoules;
    initialState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules =
        baseline.totalAtmosphereSurfaceGeopotentialEnergyJoules;
}

bool verifyHorizontalAndVerticalOverturningConsistency(
    const render::device::GraphicsDevice& graphicsDevice,
    bool enableVerticalExchange
) {
    AtmosphereWorldOptions options{};
    options.randomSeed = enableVerticalExchange ? 3854ULL : 3853ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 20.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;
    options.atmosphereConfiguration.enableVerticalTracerExchange = enableVerticalExchange;
    options.atmosphereConfiguration.verticalMassExchangeTimescaleSeconds = enableVerticalExchange ? 3600.0 : 0.0;
    options.atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 290.0;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = enableVerticalExchange ? 250.0 : 290.0;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = enableVerticalExchange;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    seedCrossPolarFlowAndRecomputeBaselines(worldState, 18.0, 24.0, enableVerticalExchange);

    const double lowerRatio = enableVerticalExchange ? 0.003 : 0.002;
    const double upperRatio = enableVerticalExchange ? 0.003 : 0.005;
    constexpr double specificEnthalpy = 8.5e5;
    simulation::planet::initializeUniformAtmosphereTracerMixingRatio(
        worldState.planetGrid, worldState.planetConfiguration,
        lowerRatio, upperRatio, specificEnthalpy, worldState.initialPlanetState
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const double courantLimit = options.atmosphereConfiguration.maximumAtmosphereCourantNumber;
    double maximumObservedCourant = 0.0;
    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        if (!advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, simulationEngine, worldState, 1, 21600.0)) {
            simulationEngine.shutdown();
            return false;
        }
        maximumObservedCourant = std::max(
            maximumObservedCourant, worldState.latestPlanetDiagnostics.atmosphereCourantFriedrichsLewyNumber
        );
    }
    simulationEngine.shutdown();

    const double referenceLayerMass =
        0.5 * options.atmosphereConfiguration.initialReferenceSurfacePressurePascals /
        worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const auto residuals = measureMixingRatioResiduals(
        worldState, lowerRatio, upperRatio, specificEnthalpy, referenceLayerMass, 1.0
    );
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const bool passed =
        residuals.allFiniteNonNegative &&
        (residuals.maximumAirMassRatio - residuals.minimumAirMassRatio) > 0.05 &&
        maximumObservedCourant <= courantLimit + 1.0e-6 &&
        residuals.maximumLowerRatioError < 1.0e-10 &&
        residuals.maximumUpperRatioError < 1.0e-10 &&
        residuals.maximumSpecificEnthalpyError < 1.0e-6 &&
        std::abs(diagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-9 &&
        std::abs(diagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-9;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (mixing ratio vertical=%d): finite=%d airRange=%.3f..%.3f maxCourant=%.3f "
            "ratioError(lower/upper)=%.2e/%.2e enthalpyError=%.2e drift(mass/enthalpy)=%.2e/%.2e\n",
            enableVerticalExchange ? 1 : 0, residuals.allFiniteNonNegative ? 1 : 0,
            residuals.minimumAirMassRatio, residuals.maximumAirMassRatio, maximumObservedCourant,
            residuals.maximumLowerRatioError, residuals.maximumUpperRatioError,
            residuals.maximumSpecificEnthalpyError,
            diagnostics.relativeAtmosphereTracerMassDrift, diagnostics.relativeAtmosphereTracerEnthalpyDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] uniform mixing ratio (vertical=%d, +1d, maxCourant=%.3f): airSpan=%.2f..%.2f "
        "maxRatioError=%.2e/%.2e massDrift=%+.2e\n",
        enableVerticalExchange ? 1 : 0, maximumObservedCourant,
        residuals.minimumAirMassRatio, residuals.maximumAirMassRatio,
        residuals.maximumLowerRatioError, residuals.maximumUpperRatioError,
        diagnostics.relativeAtmosphereTracerMassDrift
    );
    return true;
}

} // namespace

bool verifyAtmosphereTracerMixingRatioConsistency(const render::device::GraphicsDevice& graphicsDevice) {
    const bool horizontalPassed = verifyHorizontalAndVerticalOverturningConsistency(graphicsDevice, false);
    const bool verticalPassed = verifyHorizontalAndVerticalOverturningConsistency(graphicsDevice, true);
    return horizontalPassed && verticalPassed;
}

} // namespace derivean::application::test::atmosphere
