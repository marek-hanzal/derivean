#include "atmosphere/fixture/AtmosphereCirculationExperiment.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application::test::atmosphere {

ZonalCirculationSummary runHeldSuarezCirculationExperiment(
    const render::device::GraphicsDevice& graphicsDevice,
    double signedAngularVelocityRadiansPerSecond,
    int simulatedDays
) {
    ZonalCirculationSummary summary{};
    AtmosphereWorldOptions options{};
    options.randomSeed = 3844ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = false;
    options.enableTidalSpinEvolution = false;
    options.initialMeanTemperatureKelvin = 280.0;
    options.referenceFluidDepthMeters = 2000.0;
    options.spaceBackgroundTemperatureKelvin = 160.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.longwaveOpticalDepth = 1.8;
    options.atmosphereConfiguration.shortwaveOpticalDepth = 0.0;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0040;
    options.atmosphereConfiguration.minimumSurfaceWindSpeedMetersPerSecond = 3.0;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;
    options.atmosphereConfiguration.surfaceMomentumDragCoefficient = 0.0020;
    options.atmosphereConfiguration.verticalMassExchangeTimescaleSeconds = 3600.0;
    options.atmosphereConfiguration.verticalMomentumMixingTimescaleSeconds = 4.0 * 86400.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    worldState.planetConfiguration.astronomyConfiguration.enableCoriolisForce =
        std::abs(signedAngularVelocityRadiansPerSecond) > 0.0;
    worldState.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond =
        signedAngularVelocityRadiansPerSecond;

    // Seed a zonally symmetric equator-to-pole surface thermal gradient (320 K equator -> 220 K poles)
    // with completely calm atmosphere (zero prescribed wind) over a high-heat-capacity solid surface.
    const auto& grid = worldState.planetGrid;
    const auto thermodynamicMaterial = simulation::material::resolveThermodynamicMaterialIdentifier(
        worldState.planetConfiguration.primaryFluidMaterial
    );
    const auto thermodynamicProperties = simulation::material::getMaterialProperties(thermodynamicMaterial);
    const double volumetricHeatCapacity =
        thermodynamicProperties.referenceDensityKilogramsPerCubicMeter *
        thermodynamicProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double specificHeatAtmosphere =
        options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    const double poissonExponent =
        simulation::planet::computeAtmospherePoissonExponent(options.atmosphereConfiguration);
    const double exnerRatio = simulation::planet::computeAtmosphereExnerPressureRatio(
        worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[0U],
        worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[0U],
        poissonExponent
    );

    double totalSurfaceThermalJoules = 0.0;
    double totalLowerThermalJoules = 0.0;
    double totalUpperThermalJoules = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double sineLatitude = std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0);
        const double cosineSquaredLatitude = std::max(0.0, 1.0 - sineLatitude * sineLatitude);
        const double surfaceTemperatureKelvin = 220.0 + 100.0 * cosineSquaredLatitude;
        const double depthMeters = worldState.initialPlanetState.fluidDepthMeters[cellIndex];
        const double specificEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
            surfaceTemperatureKelvin, thermodynamicMaterial
        );
        const auto phaseState = simulation::material::equilibratePhaseFromEnthalpy(
            specificEnthalpy, thermodynamicMaterial
        );
        worldState.initialPlanetState.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpy;
        worldState.initialPlanetState.temperatureKelvin[cellIndex] = phaseState.temperatureKelvin;
        worldState.initialPlanetState.solidFraction[cellIndex] = phaseState.solidFraction;

        const double lowerTemperature = 220.0 + 70.0 * cosineSquaredLatitude;
        const double upperTemperature = exnerRatio * lowerTemperature;
        const double lowerMass = worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        worldState.initialPlanetState.atmosphereLowerLayerTemperatureKelvin[cellIndex] = lowerTemperature;
        worldState.initialPlanetState.atmosphereUpperLayerTemperatureKelvin[cellIndex] = upperTemperature;
        worldState.initialPlanetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            lowerMass * specificHeatAtmosphere * lowerTemperature;
        worldState.initialPlanetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            upperMass * specificHeatAtmosphere * upperTemperature;

        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        totalSurfaceThermalJoules += cellArea * volumetricHeatCapacity * depthMeters * specificEnthalpy;
        totalLowerThermalJoules += cellArea * lowerMass * specificHeatAtmosphere * lowerTemperature;
        totalUpperThermalJoules += cellArea * upperMass * specificHeatAtmosphere * upperTemperature;
    }
    worldState.initialPlanetState.initialTotalThermalEnergyJoules = totalSurfaceThermalJoules;
    worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules = totalLowerThermalJoules;
    worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules = totalUpperThermalJoules;
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        grid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return summary;
    }
    // 2 x 12-hour steps per simulated day (~450 CFL substeps per step) interleaving thermal forcing and dynamics.
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, simulatedDays * 2, 43200.0
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return summary;
    }

    const auto& state = worldState.currentPlanetState;
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    double tropicalArea = 0.0;
    double tropicalNorthArea = 0.0;
    double tropicalSouthArea = 0.0;
    double midlatitudeArea = 0.0;
    double jetBandArea = 0.0;
    double tropicalLowerZonalArea = 0.0;
    double midlatitudeLowerZonalArea = 0.0;
    double jetBandUpperZonalArea = 0.0;
    double tropicalLowerMeridionalNorthArea = 0.0;
    double tropicalLowerMeridionalSouthArea = 0.0;
    double tropicalUpperMeridionalNorthArea = 0.0;
    double tropicalUpperMeridionalSouthArea = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double latitudeDegrees =
            std::asin(std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0)) * (180.0 / std::numbers::pi);
        const double absoluteLatitude = std::abs(latitudeDegrees);
        const double lowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        if (lowerMass <= 0.0 || upperMass <= 0.0) {
            continue;
        }
        const auto& east = grid.cellEastTangents[cellIndex];
        const auto& north = grid.cellNorthTangents[cellIndex];
        const double lowerZonal = (
            state.atmosphereLowerLayerMomentumComponentX[cellIndex] * east.coordinateX +
            state.atmosphereLowerLayerMomentumComponentY[cellIndex] * east.coordinateY +
            state.atmosphereLowerLayerMomentumComponentZ[cellIndex] * east.coordinateZ
        ) / lowerMass;
        const double lowerMeridional = (
            state.atmosphereLowerLayerMomentumComponentX[cellIndex] * north.coordinateX +
            state.atmosphereLowerLayerMomentumComponentY[cellIndex] * north.coordinateY +
            state.atmosphereLowerLayerMomentumComponentZ[cellIndex] * north.coordinateZ
        ) / lowerMass;
        const double upperZonal = (
            state.atmosphereUpperLayerMomentumComponentX[cellIndex] * east.coordinateX +
            state.atmosphereUpperLayerMomentumComponentY[cellIndex] * east.coordinateY +
            state.atmosphereUpperLayerMomentumComponentZ[cellIndex] * east.coordinateZ
        ) / upperMass;
        const double upperMeridional = (
            state.atmosphereUpperLayerMomentumComponentX[cellIndex] * north.coordinateX +
            state.atmosphereUpperLayerMomentumComponentY[cellIndex] * north.coordinateY +
            state.atmosphereUpperLayerMomentumComponentZ[cellIndex] * north.coordinateZ
        ) / upperMass;
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];

        if (absoluteLatitude >= 5.0 && absoluteLatitude <= 25.0) {
            tropicalArea += cellArea;
            tropicalLowerZonalArea += cellArea * lowerZonal;
            if (latitudeDegrees > 0.0) {
                tropicalNorthArea += cellArea;
                tropicalLowerMeridionalNorthArea += cellArea * lowerMeridional;
                tropicalUpperMeridionalNorthArea += cellArea * upperMeridional;
            } else {
                tropicalSouthArea += cellArea;
                tropicalLowerMeridionalSouthArea += cellArea * lowerMeridional;
                tropicalUpperMeridionalSouthArea += cellArea * upperMeridional;
            }
        }
        if (absoluteLatitude >= 35.0 && absoluteLatitude <= 65.0) {
            midlatitudeArea += cellArea;
            midlatitudeLowerZonalArea += cellArea * lowerZonal;
        }
        if (absoluteLatitude >= 25.0 && absoluteLatitude <= 55.0) {
            jetBandArea += cellArea;
            jetBandUpperZonalArea += cellArea * upperZonal;
        }
    }

    summary.succeeded = true;
    summary.tropicalLowerZonalMetersPerSecond = tropicalLowerZonalArea / std::max(tropicalArea, 1.0);
    summary.midlatitudeLowerZonalMetersPerSecond = midlatitudeLowerZonalArea / std::max(midlatitudeArea, 1.0);
    summary.upperJetZonalMetersPerSecond = jetBandUpperZonalArea / std::max(jetBandArea, 1.0);
    summary.tropicalLowerMeridionalNorthMetersPerSecond =
        tropicalLowerMeridionalNorthArea / std::max(tropicalNorthArea, 1.0);
    summary.tropicalLowerMeridionalSouthMetersPerSecond =
        tropicalLowerMeridionalSouthArea / std::max(tropicalSouthArea, 1.0);
    summary.tropicalUpperMeridionalNorthMetersPerSecond =
        tropicalUpperMeridionalNorthArea / std::max(tropicalNorthArea, 1.0);
    summary.tropicalUpperMeridionalSouthMetersPerSecond =
        tropicalUpperMeridionalSouthArea / std::max(tropicalSouthArea, 1.0);
    summary.maximumUpperWindSpeedMetersPerSecond = diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond;
    summary.relativeMassDrift = diagnostics.relativeAtmosphereMassDrift;
    summary.relativeEnergyDrift = diagnostics.relativeEnergyBudgetDrift;
    return summary;
}

} // namespace derivean::application::test::atmosphere
