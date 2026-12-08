#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"
#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planet {

void initializeHydrostaticAtmosphereOverOrography(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    double uniformTemperatureKelvin,
    PlanetState& state
) noexcept {
    const std::uint32_t totalCellCount = grid.totalCellCount;
    const PlanetAtmosphereConfiguration& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double gravity = static_cast<double>(static_cast<float>(
        std::max(configuration.surfaceGravityMetersPerSecondSquared, 0.0)
    ));
    const double diagnosticGravity = std::max(configuration.surfaceGravityMetersPerSecondSquared, 0.0);
    const double referencePressure = std::max(atmosphereConfiguration.initialReferenceSurfacePressurePascals, 0.0);
    const double specificGasConstant = static_cast<double>(static_cast<float>(
        computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration)
    ));
    const double specificHeatCapacity = static_cast<double>(static_cast<float>(
        std::max(atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin, 0.0)
    ));
    const double minimumTemperature = std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0);
    const double maximumTemperature =
        std::max(atmosphereConfiguration.maximumAtmosphereTemperatureKelvin, minimumTemperature);
    const double temperatureKelvin = static_cast<double>(static_cast<float>(
        std::clamp(uniformTemperatureKelvin, minimumTemperature, maximumTemperature)
    ));

    state.atmosphereLowerLayerMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerMomentumComponentX.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerMomentumComponentY.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerMomentumComponentZ.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerMomentumComponentX.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerMomentumComponentY.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerMomentumComponentZ.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerTemperatureKelvin.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerTemperatureKelvin.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmospherePendingOutgassingMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereSurfaceSensibleHeatFluxWattsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    resetPlanetAtmosphereTracerStateVectors(state, totalCellCount);

    state.surfaceAtmosphericPressurePascals = 0.0;
    state.initialTotalAtmosphereMassKilograms = 0.0;
    state.initialTotalLowerAtmosphereThermalEnergyJoules = 0.0;
    state.initialTotalUpperAtmosphereThermalEnergyJoules = 0.0;
    state.initialTotalAtmosphereKineticEnergyJoules = 0.0;
    state.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    state.cumulativeOutgassedAtmosphereMassKilograms = 0.0;
    state.cumulativeOutgassedAtmosphereEnergyJoules = 0.0;
    state.cumulativeOutgassedAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    state.cumulativeAtmosphereSurfaceGeopotentialWorkJoules = 0.0;

    if (!configuration.physicsToggles.enablePlanetaryAtmosphere ||
        gravity <= 0.0 ||
        referencePressure <= 0.0 ||
        specificGasConstant <= 0.0) {
        return;
    }

    const double referenceColumnMass = referencePressure / gravity;
    const double lowerMassFraction = std::clamp(atmosphereConfiguration.lowerLayerMassFraction, 0.0, 1.0);
    const double referenceDatumMeters = configuration.referenceFluidDepthMeters;
    const double gasTimesTemperature = specificGasConstant * temperatureKelvin;

    double totalAtmosphereMassKilograms = 0.0;
    double totalLowerThermalEnergyJoules = 0.0;
    double totalUpperThermalEnergyJoules = 0.0;
    double totalSurfaceGeopotentialEnergyJoules = 0.0;
    double totalTopOfAtmosphereRadiatedPowerWatts = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double bedrockMeters = (cellIndex < state.bedrockElevationMeters.size())
            ? static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex]))
            : 0.0;
        const double fluidDepthMeters = (cellIndex < state.fluidDepthMeters.size())
            ? std::max(static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex])), 0.0)
            : 0.0;
        const double surfaceElevationMeters = bedrockMeters + fluidDepthMeters;
        const double surfaceElevationOffsetMeters = surfaceElevationMeters - referenceDatumMeters;
        const double hydrostaticFactor = std::exp(-(gravity * surfaceElevationOffsetMeters) / gasTimesTemperature);
        const double totalColumnMass = referenceColumnMass * hydrostaticFactor;
        const double lowerColumnMass = lowerMassFraction * totalColumnMass;
        const double upperColumnMass = (1.0 - lowerMassFraction) * totalColumnMass;
        const double lowerEnthalpy = lowerColumnMass * specificHeatCapacity * temperatureKelvin;
        const double upperEnthalpy = upperColumnMass * specificHeatCapacity * temperatureKelvin;

        state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerColumnMass;
        state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = upperColumnMass;
        state.atmosphereLowerLayerTemperatureKelvin[cellIndex] = (lowerColumnMass > 0.0) ? temperatureKelvin : 0.0;
        state.atmosphereUpperLayerTemperatureKelvin[cellIndex] = (upperColumnMass > 0.0) ? temperatureKelvin : 0.0;
        state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerEnthalpy;
        state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = upperEnthalpy;

        if (configuration.enableRadiativeCoolingToSpace && cellIndex < state.cellMaterialIdentifiers.size()) {
            const material::MaterialProperties opticalMaterial =
                material::getMaterialProperties(state.cellMaterialIdentifiers[cellIndex]);
            const TwoLayerOpticalProperties optics = evaluateTwoLayerOpticalProperties(
                atmosphereConfiguration, lowerColumnMass, upperColumnMass, gravity
            );
            const TwoLayerRadiativeFluxes fluxes = evaluateTwoLayerGreyRadiativeFluxes(
                optics,
                opticalMaterial.thermalEmissivity,
                material::computeSurfaceSolarAlbedo(opticalMaterial),
                0.0,
                state.temperatureKelvin[cellIndex],
                temperatureKelvin,
                temperatureKelvin,
                configuration.spaceBackgroundTemperatureKelvin
            );
            const double outgoingFlux = fluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter;
            state.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = outgoingFlux;
            state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = outgoingFlux;
            totalTopOfAtmosphereRadiatedPowerWatts += cellArea * outgoingFlux;
        }

        totalAtmosphereMassKilograms += cellArea * totalColumnMass;
        totalLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
        totalUpperThermalEnergyJoules += cellArea * upperEnthalpy;
        totalSurfaceGeopotentialEnergyJoules += cellArea * totalColumnMass * diagnosticGravity * surfaceElevationMeters;
    }

    state.initialTotalAtmosphereMassKilograms = totalAtmosphereMassKilograms;
    state.initialTotalLowerAtmosphereThermalEnergyJoules = totalLowerThermalEnergyJoules;
    state.initialTotalUpperAtmosphereThermalEnergyJoules = totalUpperThermalEnergyJoules;
    state.initialTotalAtmosphereKineticEnergyJoules = 0.0;
    state.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules = totalSurfaceGeopotentialEnergyJoules;
    if (grid.totalSurfaceAreaSquareMeters > 0.0) {
        state.surfaceAtmosphericPressurePascals =
            (totalAtmosphereMassKilograms / grid.totalSurfaceAreaSquareMeters) * gravity;
    }
    if (configuration.enableRadiativeCoolingToSpace) {
        state.lastInstantaneousRadiatedPowerWatts = totalTopOfAtmosphereRadiatedPowerWatts;
    }
}

} // namespace derivean::simulation::planet
