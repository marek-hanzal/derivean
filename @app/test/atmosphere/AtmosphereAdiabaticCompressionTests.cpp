#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

struct EquatorialAdiabaticSummary {
    bool succeeded = false;
    double lowerPressureRatio = 1.0;
    double upperPressureRatio = 1.0;
    double actualLowerTemperatureKelvin = 0.0;
    double actualUpperTemperatureKelvin = 0.0;
    double analyticLowerTemperatureKelvin = 0.0;
    double analyticUpperTemperatureKelvin = 0.0;
    double lowerSpecificEntropyChangeJoulesPerKilogramKelvin = 0.0;
    double upperSpecificEntropyChangeJoulesPerKilogramKelvin = 0.0;
    double relativeMassDrift = 0.0;
    double relativeEnergyDrift = 0.0;
};

EquatorialAdiabaticSummary runEquatorialAdiabaticCase(
    const render::device::GraphicsDevice& graphicsDevice,
    double meridionalAmplitudeMetersPerSecond,
    int stepCount,
    double stepDeltaSeconds
) {
    constexpr double uniformTemperatureKelvin = 300.0;
    EquatorialAdiabaticSummary summary{};

    AtmosphereWorldOptions options{};
    options.randomSeed = 3849ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = uniformTemperatureKelvin;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.surfaceMomentumDragCoefficient = 0.0;
    options.atmosphereConfiguration.orographicDragCoefficient = 0.0;
    options.atmosphereConfiguration.upperLayerRayleighDampingTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.verticalMassExchangeTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.verticalMomentumMixingTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = uniformTemperatureKelvin;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = uniformTemperatureKelvin;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    worldState.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    worldState.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond = 0.0;

    const auto& grid = worldState.planetGrid;
    const auto& configuration = worldState.planetConfiguration;
    const auto& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double specificHeatCapacity = atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    const double specificGasConstant =
        simulation::planet::computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration);
    const double poissonExponent = simulation::planet::computeAtmospherePoissonExponent(atmosphereConfiguration);
    const double surfaceGravity = configuration.surfaceGravityMetersPerSecondSquared;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        worldState.initialPlanetState.bedrockElevationMeters[cellIndex] = 0.0;
        worldState.initialPlanetState.fluidDepthMeters[cellIndex] = 10.0;
    }
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        grid, configuration, uniformTemperatureKelvin, worldState.initialPlanetState
    );

    double initialKineticEnergyJoules = 0.0;
    double initialBandArea = 0.0;
    double initialBandLowerPressureArea = 0.0;
    double initialBandUpperPressureArea = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto& northTangent = grid.cellNorthTangents[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double lowerMass = worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double northwardSpeed = meridionalAmplitudeMetersPerSecond * direction.coordinateY;
        const double lowerMomentumX = lowerMass * northwardSpeed * northTangent.coordinateX;
        const double lowerMomentumY = lowerMass * northwardSpeed * northTangent.coordinateY;
        const double lowerMomentumZ = lowerMass * northwardSpeed * northTangent.coordinateZ;
        const double upperMomentumX = upperMass * northwardSpeed * northTangent.coordinateX;
        const double upperMomentumY = upperMass * northwardSpeed * northTangent.coordinateY;
        const double upperMomentumZ = upperMass * northwardSpeed * northTangent.coordinateZ;

        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentX[cellIndex] = lowerMomentumX;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentY[cellIndex] = lowerMomentumY;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentZ[cellIndex] = lowerMomentumZ;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentX[cellIndex] = upperMomentumX;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentY[cellIndex] = upperMomentumY;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentZ[cellIndex] = upperMomentumZ;

        initialKineticEnergyJoules += cellArea * (
            simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                lowerMass, lowerMomentumX, lowerMomentumY, lowerMomentumZ
            ) +
            simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                upperMass, upperMomentumX, upperMomentumY, upperMomentumZ
            )
        );
        if (std::abs(direction.coordinateY) <= 0.02) {
            initialBandArea += cellArea;
            initialBandLowerPressureArea += cellArea * surfaceGravity * (upperMass + 0.5 * lowerMass);
            initialBandUpperPressureArea += cellArea * surfaceGravity * (0.5 * upperMass);
        }
    }
    worldState.initialPlanetState.initialTotalAtmosphereKineticEnergyJoules = initialKineticEnergyJoules;
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics =
        simulation::planet::computePlanetDiagnostics(grid, configuration, worldState.initialPlanetState);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return summary;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, stepCount, stepDeltaSeconds
    );
    simulationEngine.shutdown();
    if (!evolved || initialBandArea <= 0.0) {
        return summary;
    }

    const auto& finalState = worldState.currentPlanetState;
    double finalBandLowerPressureArea = 0.0;
    double finalBandUpperPressureArea = 0.0;
    double finalBandLowerTemperatureArea = 0.0;
    double finalBandUpperTemperatureArea = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) > 0.02) {
            continue;
        }
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double lowerMass = finalState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = finalState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        finalBandLowerPressureArea += cellArea * surfaceGravity * (upperMass + 0.5 * lowerMass);
        finalBandUpperPressureArea += cellArea * surfaceGravity * (0.5 * upperMass);
        finalBandLowerTemperatureArea += cellArea * finalState.atmosphereLowerLayerTemperatureKelvin[cellIndex];
        finalBandUpperTemperatureArea += cellArea * finalState.atmosphereUpperLayerTemperatureKelvin[cellIndex];
    }

    summary.succeeded = true;
    summary.lowerPressureRatio = finalBandLowerPressureArea / initialBandLowerPressureArea;
    summary.upperPressureRatio = finalBandUpperPressureArea / initialBandUpperPressureArea;
    summary.actualLowerTemperatureKelvin = finalBandLowerTemperatureArea / initialBandArea;
    summary.actualUpperTemperatureKelvin = finalBandUpperTemperatureArea / initialBandArea;
    summary.analyticLowerTemperatureKelvin =
        uniformTemperatureKelvin * std::pow(summary.lowerPressureRatio, poissonExponent);
    summary.analyticUpperTemperatureKelvin =
        uniformTemperatureKelvin * std::pow(summary.upperPressureRatio, poissonExponent);
    summary.lowerSpecificEntropyChangeJoulesPerKilogramKelvin =
        specificHeatCapacity * std::log(summary.actualLowerTemperatureKelvin / uniformTemperatureKelvin) -
        specificGasConstant * std::log(summary.lowerPressureRatio);
    summary.upperSpecificEntropyChangeJoulesPerKilogramKelvin =
        specificHeatCapacity * std::log(summary.actualUpperTemperatureKelvin / uniformTemperatureKelvin) -
        specificGasConstant * std::log(summary.upperPressureRatio);
    summary.relativeMassDrift = worldState.latestPlanetDiagnostics.relativeAtmosphereMassDrift;
    summary.relativeEnergyDrift = worldState.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
    return summary;
}

bool checkAdiabaticCase(
    const char* label,
    const EquatorialAdiabaticSummary& summary,
    double expectedDirectionSign
) {
    const double lowerTemperatureError =
        std::abs(summary.actualLowerTemperatureKelvin - summary.analyticLowerTemperatureKelvin);
    const double upperTemperatureError =
        std::abs(summary.actualUpperTemperatureKelvin - summary.analyticUpperTemperatureKelvin);
    const bool directionValid = (expectedDirectionSign > 0.0)
        ? (summary.lowerPressureRatio > 1.0005 && summary.actualLowerTemperatureKelvin > 300.05)
        : ((expectedDirectionSign < 0.0)
               ? (summary.lowerPressureRatio < 0.9995 && summary.actualLowerTemperatureKelvin < 299.95)
               : (std::abs(summary.lowerPressureRatio - 1.0) < 1.0e-12 &&
                  std::abs(summary.actualLowerTemperatureKelvin - 300.0) < 1.0e-5));
    const double temperatureTolerance = (expectedDirectionSign == 0.0) ? 1.0e-5 : 0.005;
    const double entropyTolerance = (expectedDirectionSign == 0.0) ? 1.0e-5 : 0.02;
    const bool passed =
        summary.succeeded &&
        directionValid &&
        lowerTemperatureError < temperatureTolerance &&
        upperTemperatureError < temperatureTolerance &&
        std::abs(summary.lowerSpecificEntropyChangeJoulesPerKilogramKelvin) < entropyTolerance &&
        std::abs(summary.upperSpecificEntropyChangeJoulesPerKilogramKelvin) < entropyTolerance &&
        std::abs(summary.relativeMassDrift) < 1.0e-11 &&
        std::abs(summary.relativeEnergyDrift) < 1.0e-10;
    std::printf(
        "[test-atmosphere-dynamics] adiabatic %s: p1Ratio=%.6f T1=%.6f (analytic=%.6f dS=%+.4e) "
        "T2=%.6f (analytic=%.6f dS=%+.4e) dE=%+.2e\n",
        label, summary.lowerPressureRatio, summary.actualLowerTemperatureKelvin,
        summary.analyticLowerTemperatureKelvin, summary.lowerSpecificEntropyChangeJoulesPerKilogramKelvin,
        summary.actualUpperTemperatureKelvin, summary.analyticUpperTemperatureKelvin,
        summary.upperSpecificEntropyChangeJoulesPerKilogramKelvin, summary.relativeEnergyDrift
    );
    if (!passed) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (adiabatic %s)\n", label);
    }
    return passed;
}

} // namespace

bool verifyAtmosphereAdiabaticCompressionAndExpansion(const render::device::GraphicsDevice& graphicsDevice) {
    const auto convergence600 = runEquatorialAdiabaticCase(graphicsDevice, -20.0, 1, 600.0);
    const auto convergence300 = runEquatorialAdiabaticCase(graphicsDevice, -20.0, 1, 300.0);
    const auto convergenceSplit = runEquatorialAdiabaticCase(graphicsDevice, -20.0, 10, 60.0);
    const auto expansion600 = runEquatorialAdiabaticCase(graphicsDevice, 20.0, 1, 600.0);
    const auto zeroWind600 = runEquatorialAdiabaticCase(graphicsDevice, 0.0, 1, 600.0);

    return checkAdiabaticCase("convergence +600s", convergence600, 1.0) &&
           checkAdiabaticCase("convergence +300s", convergence300, 1.0) &&
           checkAdiabaticCase("convergence 10x60s", convergenceSplit, 1.0) &&
           checkAdiabaticCase("expansion +600s", expansion600, -1.0) &&
           checkAdiabaticCase("zero-wind +600s", zeroWind600, 0.0);
}

} // namespace derivean::application::test::atmosphere
