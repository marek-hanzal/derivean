#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::application::test::atmosphere {

namespace {

bool verifyCrossPolarAdiabaticFlowConservation(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double baselineTemperatureKelvin = 290.0;
    AtmosphereWorldOptions options{};
    options.randomSeed = 3842ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = baselineTemperatureKelvin;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = baselineTemperatureKelvin;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 240.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto& grid = worldState.planetGrid;
    const double specificHeat = options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;

    // Seed gentle topography (0..4,000 m) and strong cross-polar solid-body flow around the X axis
    // (velocity = omega_cross * cross(e_x, n) = (0, -v0 * n_z, +v0 * n_y)) sweeping straight over both poles.
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double ridgeElevationMeters = 4000.0 * std::max(0.0, direction.coordinateX * direction.coordinateZ);
        worldState.initialPlanetState.bedrockElevationMeters[cellIndex] = ridgeElevationMeters;
    }
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        grid, worldState.planetConfiguration, baselineTemperatureKelvin, worldState.initialPlanetState
    );

    constexpr double crossPolarSpeedMetersPerSecond = 35.0;
    double initialKineticEnergyJoules = 0.0;
    double initialLowerThermalEnergyJoules = 0.0;
    double initialUpperThermalEnergyJoules = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double velocityY = -crossPolarSpeedMetersPerSecond * direction.coordinateZ;
        const double velocityZ = crossPolarSpeedMetersPerSecond * direction.coordinateY;
        const double lowerMass = worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double thermalPerturbationKelvin = 20.0 * (1.0 - direction.coordinateY * direction.coordinateY);
        const double lowerTemperature = baselineTemperatureKelvin + thermalPerturbationKelvin;
        const double upperTemperature = 235.0 + 0.5 * thermalPerturbationKelvin;

        worldState.initialPlanetState.atmosphereLowerLayerTemperatureKelvin[cellIndex] = lowerTemperature;
        worldState.initialPlanetState.atmosphereUpperLayerTemperatureKelvin[cellIndex] = upperTemperature;
        worldState.initialPlanetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            lowerMass * specificHeat * lowerTemperature;
        worldState.initialPlanetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            upperMass * specificHeat * upperTemperature;

        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentX[cellIndex] = 0.0;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentY[cellIndex] = lowerMass * velocityY;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentZ[cellIndex] = lowerMass * velocityZ;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentX[cellIndex] = 0.0;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentY[cellIndex] = upperMass * velocityY;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentZ[cellIndex] = upperMass * velocityZ;

        initialLowerThermalEnergyJoules +=
            cellArea * worldState.initialPlanetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex];
        initialUpperThermalEnergyJoules +=
            cellArea * worldState.initialPlanetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex];
        initialKineticEnergyJoules += cellArea * (
            simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                lowerMass, 0.0, lowerMass * velocityY, lowerMass * velocityZ
            ) +
            simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                upperMass, 0.0, upperMass * velocityY, upperMass * velocityZ
            )
        );
    }
    worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules = initialLowerThermalEnergyJoules;
    worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules = initialUpperThermalEnergyJoules;
    worldState.initialPlanetState.initialTotalAtmosphereKineticEnergyJoules = initialKineticEnergyJoules;
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        grid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 8, 21600.0
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& state = worldState.currentPlanetState;
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double globalMeanColumnMass =
        diagnostics.totalAtmosphereMassKilograms / grid.totalSurfaceAreaSquareMeters;
    const double polarSineThreshold = std::sin(80.0 * std::numbers::pi / 180.0);
    double maximumPolarColumnMass = 0.0;
    double minimumPolarColumnMass = std::numeric_limits<double>::max();
    std::uint32_t polarCellCount = 0U;
    bool allFiniteAndPositive = true;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double lowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double columnMass = lowerMass + upperMass;
        if (!std::isfinite(columnMass) || lowerMass <= 0.0 || upperMass <= 0.0 ||
            !std::isfinite(state.atmosphereLowerLayerTemperatureKelvin[cellIndex]) ||
            !std::isfinite(state.atmosphereUpperLayerTemperatureKelvin[cellIndex])) {
            allFiniteAndPositive = false;
            break;
        }
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) >= polarSineThreshold) {
            maximumPolarColumnMass = std::max(maximumPolarColumnMass, columnMass);
            minimumPolarColumnMass = std::min(minimumPolarColumnMass, columnMass);
            ++polarCellCount;
        }
    }

    const double polarMaximumRatio = maximumPolarColumnMass / std::max(globalMeanColumnMass, 1.0);
    const double polarMinimumRatio = minimumPolarColumnMass / std::max(globalMeanColumnMass, 1.0);
    const double kineticLossJoules = initialKineticEnergyJoules - diagnostics.totalAtmosphereKineticEnergyJoules;
    const double thermalGainJoules =
        (diagnostics.totalLowerAtmosphereThermalEnergyJoules + diagnostics.totalUpperAtmosphereThermalEnergyJoules) -
        (initialLowerThermalEnergyJoules + initialUpperThermalEnergyJoules);
    const double surfaceAtmosphereResidual = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));

    const bool passed =
        allFiniteAndPositive &&
        polarCellCount > 0U &&
        polarMaximumRatio < 1.5 &&
        polarMinimumRatio > 0.5 &&
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond > 5.0 &&
        kineticLossJoules > 0.0 &&
        thermalGainJoules > 0.0 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-8 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        surfaceAtmosphereResidual < 1.0e-8;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (cross-polar conservation): finite=%d polarRatio=%.3f..%.3f "
            "kineticLoss=%.3e thermalGain=%.3e massDrift=%.3e energyDrift=%.3e residual=%.3e\n",
            allFiniteAndPositive ? 1 : 0,
            polarMinimumRatio,
            polarMaximumRatio,
            kineticLossJoules,
            thermalGainJoules,
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift,
            surfaceAtmosphereResidual
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-dynamics] cross-polar flow (+2d): polarMassRatio=%.3f..%.3f "
        "dragHeat=%.3e J massDrift=%+.2e energyDrift=%+.2e\n",
        polarMinimumRatio,
        polarMaximumRatio,
        thermalGainJoules,
        diagnostics.relativeAtmosphereMassDrift,
        diagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

bool verifyCoupledSolarRadiativeDynamicsClosure(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3843ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.enableInteriorGeothermalHeat = true;
    options.enableRadiogenicDecay = true;
    options.initialMeanTemperatureKelvin = 310.0;
    options.referenceFluidDepthMeters = 200.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto expectedPlan = simulation::pipeline::compileProductionSimulationPlan(worldState.planetConfiguration);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 4, 21600.0
    );
    const auto dispatchTrace = simulationEngine.executionDispatchTrace();
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double surfaceAtmosphereResidual = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
    const bool passMaskMatches =
        expectedPlan.isValid &&
        dispatchTrace.lastPlanetStepPassMask == expectedPlan.planetStepGraph.activeDispatchPassIdentifierMask;
    const bool passed =
        passMaskMatches &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber > 0.0 &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber < 0.6 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-10 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        surfaceAtmosphereResidual < 1.0e-7;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (coupled solar+dynamics): passMask=%d courant=%.3f "
            "massDrift=%.3e energyDrift=%.3e residual=%.3e\n",
            passMaskMatches ? 1 : 0,
            diagnostics.atmosphereCourantFriedrichsLewyNumber,
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift,
            surfaceAtmosphereResidual
        );
        return false;
    }
    return true;
}

} // namespace

bool verifyAtmosphereDynamicConservation(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyCrossPolarAdiabaticFlowConservation(graphicsDevice) &&
           verifyCoupledSolarRadiativeDynamicsClosure(graphicsDevice);
}

} // namespace derivean::application::test::atmosphere
