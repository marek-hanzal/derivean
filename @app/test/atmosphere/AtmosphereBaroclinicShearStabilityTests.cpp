#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereBaroclinicShearStability(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double uniformTemperatureKelvin = 290.0;
    constexpr double lowerZonalWindMetersPerSecond = 18.0;
    constexpr double upperZonalWindMetersPerSecond = 24.0;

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
    const auto& grid = worldState.planetGrid;
    const auto& planetConfiguration = worldState.planetConfiguration;
    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    const double specificHeatCapacity = atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    const double surfaceGravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double distanceSquared =
            (direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
            direction.coordinateY * direction.coordinateY +
            direction.coordinateZ * direction.coordinateZ;
        worldState.initialPlanetState.bedrockElevationMeters[cellIndex] =
            800.0 * std::exp(-distanceSquared / 0.08);
    }
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        grid, planetConfiguration, uniformTemperatureKelvin, worldState.initialPlanetState
    );

    // Seed an opposing-layer baroclinic internal mass-partition mode (m_1 + m_2 = m_tot(z_s)) with
    // sheared zonal winds and verticalMassExchange = 0 across both flat terrain and the 800 m hill.
    double initialLowerThermalEnergyJoules = 0.0;
    double initialUpperThermalEnergyJoules = 0.0;
    double initialKineticEnergyJoules = 0.0;
    double initialRawTotalEnergyJoules = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double totalColumnMass =
            worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] +
            worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerFraction = std::clamp(
            0.5 + 0.14 * direction.coordinateY +
                0.06 * std::sin(4.0 * direction.coordinateX) * std::cos(3.0 * direction.coordinateZ),
            0.25,
            0.75
        );
        const double lowerMass = lowerFraction * totalColumnMass;
        const double upperMass = totalColumnMass - lowerMass;
        const double lowerEnthalpy = lowerMass * specificHeatCapacity * uniformTemperatureKelvin;
        const double upperEnthalpy = upperMass * specificHeatCapacity * uniformTemperatureKelvin;

        const double eastwardX = -direction.coordinateZ;
        const double eastwardZ = direction.coordinateX;
        const double lowerMomentumX = lowerMass * lowerZonalWindMetersPerSecond * eastwardX;
        const double lowerMomentumZ = lowerMass * lowerZonalWindMetersPerSecond * eastwardZ;
        const double upperMomentumX = upperMass * upperZonalWindMetersPerSecond * eastwardX;
        const double upperMomentumZ = upperMass * upperZonalWindMetersPerSecond * eastwardZ;

        worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerMass;
        worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = upperMass;
        worldState.initialPlanetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerEnthalpy;
        worldState.initialPlanetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = upperEnthalpy;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentX[cellIndex] = lowerMomentumX;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentY[cellIndex] = 0.0;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentZ[cellIndex] = lowerMomentumZ;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentX[cellIndex] = upperMomentumX;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentY[cellIndex] = 0.0;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentZ[cellIndex] = upperMomentumZ;

        const double lowerKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            lowerMass, lowerMomentumX, 0.0, lowerMomentumZ
        );
        const double upperKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            upperMass, upperMomentumX, 0.0, upperMomentumZ
        );
        const double surfaceElevationMeters =
            static_cast<double>(static_cast<float>(worldState.initialPlanetState.bedrockElevationMeters[cellIndex])) +
            std::max(static_cast<double>(static_cast<float>(worldState.initialPlanetState.fluidDepthMeters[cellIndex])), 0.0);

        initialLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
        initialUpperThermalEnergyJoules += cellArea * upperEnthalpy;
        initialKineticEnergyJoules += cellArea * (lowerKinetic + upperKinetic);
        initialRawTotalEnergyJoules +=
            cellArea * (lowerEnthalpy + upperEnthalpy + lowerKinetic + upperKinetic +
                        totalColumnMass * surfaceGravity * surfaceElevationMeters);
    }

    worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules = initialLowerThermalEnergyJoules;
    worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules = initialUpperThermalEnergyJoules;
    worldState.initialPlanetState.initialTotalAtmosphereKineticEnergyJoules = initialKineticEnergyJoules;
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        grid, planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    const double courantLimit = atmosphereConfiguration.maximumAtmosphereCourantNumber;
    double maximumObservedCourant = 0.0;
    double maximumObservedLowerWind = 0.0;
    double maximumObservedUpperWind = 0.0;
    bool everyStepWithinBounds = true;
    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        if (!advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, simulationEngine, worldState, 1, 21600.0)) {
            simulationEngine.shutdown();
            return false;
        }
        const auto& stepDiagnostics = worldState.latestPlanetDiagnostics;
        maximumObservedCourant = std::max(maximumObservedCourant, stepDiagnostics.atmosphereCourantFriedrichsLewyNumber);
        maximumObservedLowerWind = std::max(maximumObservedLowerWind, stepDiagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond);
        maximumObservedUpperWind = std::max(maximumObservedUpperWind, stepDiagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond);
        if (!std::isfinite(stepDiagnostics.atmosphereCourantFriedrichsLewyNumber) ||
            stepDiagnostics.atmosphereCourantFriedrichsLewyNumber <= 0.0 ||
            stepDiagnostics.atmosphereCourantFriedrichsLewyNumber > courantLimit + 1.0e-6 ||
            stepDiagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond >= 80.0 ||
            stepDiagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond >= 80.0) {
            everyStepWithinBounds = false;
        }
    }
    simulationEngine.shutdown();

    double minimumLowerMass = std::numeric_limits<double>::max();
    double minimumUpperMass = std::numeric_limits<double>::max();
    double finalRawTotalEnergyJoules = 0.0;
    bool allCellsFinite = true;
    const auto& finalState = worldState.currentPlanetState;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double lowerMass = finalState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = finalState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerTemperature = finalState.atmosphereLowerLayerTemperatureKelvin[cellIndex];
        const double upperTemperature = finalState.atmosphereUpperLayerTemperatureKelvin[cellIndex];
        if (!std::isfinite(lowerMass) || !std::isfinite(upperMass) ||
            !std::isfinite(lowerTemperature) || !std::isfinite(upperTemperature) ||
            lowerTemperature < 100.0 || upperTemperature < 100.0) {
            allCellsFinite = false;
            break;
        }
        minimumLowerMass = std::min(minimumLowerMass, lowerMass);
        minimumUpperMass = std::min(minimumUpperMass, upperMass);
        const double lowerKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            lowerMass,
            finalState.atmosphereLowerLayerMomentumComponentX[cellIndex],
            finalState.atmosphereLowerLayerMomentumComponentY[cellIndex],
            finalState.atmosphereLowerLayerMomentumComponentZ[cellIndex]
        );
        const double upperKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            upperMass,
            finalState.atmosphereUpperLayerMomentumComponentX[cellIndex],
            finalState.atmosphereUpperLayerMomentumComponentY[cellIndex],
            finalState.atmosphereUpperLayerMomentumComponentZ[cellIndex]
        );
        const double surfaceElevationMeters =
            static_cast<double>(static_cast<float>(finalState.bedrockElevationMeters[cellIndex])) +
            std::max(static_cast<double>(static_cast<float>(finalState.fluidDepthMeters[cellIndex])), 0.0);
        finalRawTotalEnergyJoules += grid.cellAreasSquareMeters[cellIndex] * (
            finalState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] +
            finalState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] +
            lowerKinetic + upperKinetic +
            (lowerMass + upperMass) * surfaceGravity * surfaceElevationMeters
        );
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double rawEnergyDrift =
        (finalRawTotalEnergyJoules - initialRawTotalEnergyJoules) / std::max(initialRawTotalEnergyJoules, 1.0);
    const bool passed =
        allCellsFinite &&
        everyStepWithinBounds &&
        minimumLowerMass > 1000.0 &&
        minimumUpperMass > 1000.0 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-10 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
        std::abs(rawEnergyDrift) < 1.0e-10;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (baroclinic shear 24h): finite=%d bounds=%d maxCourant=%.4f (<=%.2f) "
            "peakWind=%.1f/%.1f m/s minMass=%.1f/%.1f massDrift=%.3e energyDrift=%.3e rawDrift=%.3e\n",
            allCellsFinite ? 1 : 0, everyStepWithinBounds ? 1 : 0, maximumObservedCourant, courantLimit,
            maximumObservedLowerWind, maximumObservedUpperWind, minimumLowerMass, minimumUpperMass,
            diagnostics.relativeAtmosphereMassDrift, diagnostics.relativeEnergyBudgetDrift, rawEnergyDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-dynamics] baroclinic shear stability (vertical=0, +24h): maxCourant=%.3f (<=%.2f) "
        "peakWind=%.1f/%.1f m/s minMass=%.0f/%.0f kg/m^2 massDrift=%+.2e rawEnergyDrift=%+.2e\n",
        maximumObservedCourant, courantLimit, maximumObservedLowerWind, maximumObservedUpperWind,
        minimumLowerMass, minimumUpperMass, diagnostics.relativeAtmosphereMassDrift, rawEnergyDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
