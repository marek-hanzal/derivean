#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::application::test::atmosphere {

namespace {

bool runHorizontalInterfaceMountainRestCase(
    const render::device::GraphicsDevice& graphicsDevice,
    double horizontalInterfaceElevationMeters,
    bool requireMassRatioAboveFifteen
) {
    constexpr double uniformAtmosphereTemperatureKelvin = 288.0;
    AtmosphereWorldOptions options{};
    options.randomSeed = 3841ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = uniformAtmosphereTemperatureKelvin;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.surfaceMomentumDragCoefficient = 0.0;
    options.atmosphereConfiguration.orographicDragCoefficient = 0.0;
    options.atmosphereConfiguration.upperLayerRayleighDampingTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.verticalMassExchangeTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.verticalMomentumMixingTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = uniformAtmosphereTemperatureKelvin;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = uniformAtmosphereTemperatureKelvin;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto& grid = worldState.planetGrid;
    const auto& planetConfiguration = worldState.planetConfiguration;
    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double distanceSquared =
            (direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
            direction.coordinateY * direction.coordinateY +
            direction.coordinateZ * direction.coordinateZ;
        worldState.initialPlanetState.bedrockElevationMeters[cellIndex] =
            8000.0 * std::exp(-distanceSquared / 0.06);
    }
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        grid, planetConfiguration, uniformAtmosphereTemperatureKelvin, worldState.initialPlanetState
    );

    const double gpuGravity =
        static_cast<double>(static_cast<float>(planetConfiguration.surfaceGravityMetersPerSecondSquared));
    const double diagnosticGravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double gpuSpecificGasConstant = static_cast<double>(static_cast<float>(
        simulation::planet::computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration)
    ));
    const double gpuSpecificHeatCapacity = static_cast<double>(static_cast<float>(
        atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin
    ));
    const double referenceColumnMass =
        atmosphereConfiguration.initialReferenceSurfacePressurePascals / gpuGravity;
    const double constantUpperLayerMass = referenceColumnMass * std::exp(
        -(gpuGravity * horizontalInterfaceElevationMeters) /
        (gpuSpecificGasConstant * uniformAtmosphereTemperatureKelvin)
    );

    double minimumInterfaceGeopotential = std::numeric_limits<double>::max();
    double maximumInterfaceGeopotential = std::numeric_limits<double>::lowest();
    double minimumLowerLayerMass = std::numeric_limits<double>::max();
    double minimumMassRatio = std::numeric_limits<double>::max();
    double maximumMassRatio = 0.0;
    double initialLowerThermalEnergyJoules = 0.0;
    double initialUpperThermalEnergyJoules = 0.0;
    double initialRawTotalEnergyJoules = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double totalColumnMass =
            worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] +
            worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerColumnMass = totalColumnMass - constantUpperLayerMass;
        const double upperColumnMass = constantUpperLayerMass;
        const double surfaceElevationMeters =
            static_cast<double>(static_cast<float>(worldState.initialPlanetState.bedrockElevationMeters[cellIndex])) +
            std::max(static_cast<double>(static_cast<float>(worldState.initialPlanetState.fluidDepthMeters[cellIndex])), 0.0);
        const double interfaceGeopotential =
            gpuGravity * surfaceElevationMeters +
            gpuSpecificGasConstant * uniformAtmosphereTemperatureKelvin * std::log(totalColumnMass / upperColumnMass);
        minimumInterfaceGeopotential = std::min(minimumInterfaceGeopotential, interfaceGeopotential);
        maximumInterfaceGeopotential = std::max(maximumInterfaceGeopotential, interfaceGeopotential);
        minimumLowerLayerMass = std::min(minimumLowerLayerMass, lowerColumnMass);
        minimumMassRatio = std::min(minimumMassRatio, lowerColumnMass / upperColumnMass);
        maximumMassRatio = std::max(maximumMassRatio, lowerColumnMass / upperColumnMass);

        const double lowerEnthalpy = lowerColumnMass * gpuSpecificHeatCapacity * uniformAtmosphereTemperatureKelvin;
        const double upperEnthalpy = upperColumnMass * gpuSpecificHeatCapacity * uniformAtmosphereTemperatureKelvin;
        worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerColumnMass;
        worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = upperColumnMass;
        worldState.initialPlanetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerEnthalpy;
        worldState.initialPlanetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = upperEnthalpy;
        initialLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
        initialUpperThermalEnergyJoules += cellArea * upperEnthalpy;
        initialRawTotalEnergyJoules +=
            cellArea * (lowerEnthalpy + upperEnthalpy + totalColumnMass * diagnosticGravity * surfaceElevationMeters);
    }

    worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules = initialLowerThermalEnergyJoules;
    worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules = initialUpperThermalEnergyJoules;
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        grid, planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 4, 21600.0
    );
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> atmosphereStates;
    const bool downloaded = evolved && simulationEngine.downloadActivePlanetAtmosphereStates(atmosphereStates);
    simulationEngine.shutdown();
    if (!downloaded || atmosphereStates.size() != grid.totalCellCount) {
        return false;
    }

    double maximumRawLowerSpeed = 0.0;
    double maximumRawUpperSpeed = 0.0;
    double finalRawTotalEnergyJoules = 0.0;
    const auto& finalState = worldState.currentPlanetState;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& cell = atmosphereStates[cellIndex];
        const double lowerMass =
            static_cast<double>(cell.lowerLayerMassKilogramsPerSquareMeterHigh) +
            static_cast<double>(cell.lowerLayerMassKilogramsPerSquareMeterLow);
        const double upperMass =
            static_cast<double>(cell.upperLayerMassKilogramsPerSquareMeterHigh) +
            static_cast<double>(cell.upperLayerMassKilogramsPerSquareMeterLow);
        if (lowerMass > 0.0) {
            maximumRawLowerSpeed = std::max(
                maximumRawLowerSpeed,
                std::hypot(
                    static_cast<double>(cell.lowerLayerMomentumComponentX),
                    static_cast<double>(cell.lowerLayerMomentumComponentY),
                    static_cast<double>(cell.lowerLayerMomentumComponentZ)
                ) / lowerMass
            );
        }
        if (upperMass > 0.0) {
            maximumRawUpperSpeed = std::max(
                maximumRawUpperSpeed,
                std::hypot(
                    static_cast<double>(cell.upperLayerMomentumComponentX),
                    static_cast<double>(cell.upperLayerMomentumComponentY),
                    static_cast<double>(cell.upperLayerMomentumComponentZ)
                ) / upperMass
            );
        }
        const double surfaceElevationMeters =
            static_cast<double>(static_cast<float>(finalState.bedrockElevationMeters[cellIndex])) +
            std::max(static_cast<double>(static_cast<float>(finalState.fluidDepthMeters[cellIndex])), 0.0);
        const double lowerKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            finalState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex],
            finalState.atmosphereLowerLayerMomentumComponentX[cellIndex],
            finalState.atmosphereLowerLayerMomentumComponentY[cellIndex],
            finalState.atmosphereLowerLayerMomentumComponentZ[cellIndex]
        );
        const double upperKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            finalState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex],
            finalState.atmosphereUpperLayerMomentumComponentX[cellIndex],
            finalState.atmosphereUpperLayerMomentumComponentY[cellIndex],
            finalState.atmosphereUpperLayerMomentumComponentZ[cellIndex]
        );
        finalRawTotalEnergyJoules += grid.cellAreasSquareMeters[cellIndex] * (
            finalState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] +
            finalState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] +
            lowerKinetic + upperKinetic +
            (finalState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] +
             finalState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex]) *
                diagnosticGravity * surfaceElevationMeters
        );
    }

    const double interfaceGeopotentialSpread = maximumInterfaceGeopotential - minimumInterfaceGeopotential;
    const double rawEnergyRelativeDrift =
        (finalRawTotalEnergyJoules - initialRawTotalEnergyJoules) / std::max(initialRawTotalEnergyJoules, 1.0);
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const bool ratioRegimeValid = requireMassRatioAboveFifteen
        ? (minimumMassRatio < 15.0 && maximumMassRatio > 30.0)
        : (maximumMassRatio < 15.0);
    const bool passed =
        minimumLowerLayerMass > 1000.0 &&
        ratioRegimeValid &&
        interfaceGeopotentialSpread < 1.0e-8 &&
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond < 1.0e-5 &&
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond < 1.0e-5 &&
        maximumRawLowerSpeed < 1.0e-5 &&
        maximumRawUpperSpeed < 1.0e-5 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-12 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-12 &&
        std::abs(rawEnergyRelativeDrift) < 1.0e-12;
    std::printf(
        "[test-atmosphere-dynamics] mountain rest horizontal-interface (%.0f km, m1/m2=%.1f..%.1f, +1d): "
        "phi12Spread=%.2e maxWind(L/U)=%.2e/%.2e m/s massDrift=%+.2e rawEnergyDrift=%+.2e\n",
        horizontalInterfaceElevationMeters * 0.001, minimumMassRatio, maximumMassRatio,
        interfaceGeopotentialSpread, maximumRawLowerSpeed, maximumRawUpperSpeed,
        diagnostics.relativeAtmosphereMassDrift, rawEnergyRelativeDrift
    );
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (horizontal-interface %.0f km): ratioOk=%d\n",
            horizontalInterfaceElevationMeters * 0.001, ratioRegimeValid ? 1 : 0
        );
        return false;
    }
    return true;
}

} // namespace

bool verifyAtmosphereHorizontalInterfaceMountainRest(const render::device::GraphicsDevice& graphicsDevice) {
    return runHorizontalInterfaceMountainRestCase(graphicsDevice, 12000.0, false) &&
           runHorizontalInterfaceMountainRestCase(graphicsDevice, 30000.0, true);
}

} // namespace derivean::application::test::atmosphere
