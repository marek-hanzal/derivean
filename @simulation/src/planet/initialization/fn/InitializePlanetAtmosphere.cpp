#include "planet/initialization/fn/InitializePlanetAtmosphere.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"
#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"

#include <algorithm>

namespace derivean::simulation::planet {

void initializePlanetAtmosphere(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double& initialRadiatedPowerWatts
) noexcept {
    const std::uint32_t totalCellCount = grid.totalCellCount;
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

    if (!configuration.physicsToggles.enablePlanetaryAtmosphere) {
        return;
    }

    const PlanetAtmosphereConfiguration& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double gravity = configuration.surfaceGravityMetersPerSecondSquared;
    const double initialPressure = atmosphereConfiguration.initialReferenceSurfacePressurePascals;
    if (gravity <= 0.0 || initialPressure <= 0.0) {
        return;
    }

    const double totalColumnMass = initialPressure / gravity;
    const double lowerMassFraction = std::clamp(atmosphereConfiguration.lowerLayerMassFraction, 0.0, 1.0);
    const double lowerColumnMass = lowerMassFraction * totalColumnMass;
    const double upperColumnMass = (1.0 - lowerMassFraction) * totalColumnMass;
    const double specificHeatCapacity =
        std::max(atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin, 0.0);
    const double poissonExponent = computeAtmospherePoissonExponent(atmosphereConfiguration);
    const double exnerPressureRatio =
        computeAtmosphereExnerPressureRatio(lowerColumnMass, upperColumnMass, poissonExponent);
    const double minimumTemperature = std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 0.0);
    const double maximumTemperature =
        std::max(atmosphereConfiguration.maximumAtmosphereTemperatureKelvin, minimumTemperature);

    const TwoLayerOpticalProperties opticalProperties = evaluateTwoLayerOpticalProperties(
        atmosphereConfiguration, lowerColumnMass, upperColumnMass, gravity
    );

    double totalAtmosphereMassKilograms = 0.0;
    double totalLowerThermalEnergyJoules = 0.0;
    double totalUpperThermalEnergyJoules = 0.0;
    double totalAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double totalTopOfAtmosphereRadiatedPowerWatts = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double surfaceTemperature = state.temperatureKelvin[cellIndex];
        const double bedrockMeters = (cellIndex < state.bedrockElevationMeters.size())
            ? static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex]))
            : 0.0;
        const double fluidDepthMeters = (cellIndex < state.fluidDepthMeters.size())
            ? std::max(static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex])), 0.0)
            : 0.0;
        const double surfaceGeopotentialJoulesPerKilogram = gravity * (bedrockMeters + fluidDepthMeters);

        const double lowerTemperature = (lowerColumnMass > 0.0)
            ? std::clamp(
                  (atmosphereConfiguration.initialLowerLayerTemperatureKelvin >= 0.0)
                      ? atmosphereConfiguration.initialLowerLayerTemperatureKelvin
                      : surfaceTemperature,
                  minimumTemperature,
                  maximumTemperature
              )
            : 0.0;
        const double upperTemperatureReference = (lowerColumnMass > 0.0)
            ? (exnerPressureRatio * lowerTemperature)
            : surfaceTemperature;
        const double upperTemperature = (upperColumnMass > 0.0)
            ? std::clamp(
                  (atmosphereConfiguration.initialUpperLayerTemperatureKelvin >= 0.0)
                      ? atmosphereConfiguration.initialUpperLayerTemperatureKelvin
                      : upperTemperatureReference,
                  minimumTemperature,
                  maximumTemperature
              )
            : 0.0;

        const double lowerEnthalpy = lowerColumnMass * specificHeatCapacity * lowerTemperature;
        const double upperEnthalpy = upperColumnMass * specificHeatCapacity * upperTemperature;

        state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerColumnMass;
        state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = upperColumnMass;
        state.atmosphereLowerLayerTemperatureKelvin[cellIndex] = lowerTemperature;
        state.atmosphereUpperLayerTemperatureKelvin[cellIndex] = upperTemperature;
        state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerEnthalpy;
        state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = upperEnthalpy;

        const material::MaterialProperties opticalMaterial =
            material::getMaterialProperties(state.cellMaterialIdentifiers[cellIndex]);
        double topOfAtmosphereOutgoingFlux = 0.0;
        if (configuration.enableRadiativeCoolingToSpace) {
            const TwoLayerRadiativeFluxes fluxes = evaluateTwoLayerGreyRadiativeFluxes(
                opticalProperties,
                opticalMaterial.thermalEmissivity,
                material::computeSurfaceSolarAlbedo(opticalMaterial),
                0.0,
                surfaceTemperature,
                lowerTemperature,
                upperTemperature,
                configuration.spaceBackgroundTemperatureKelvin
            );
            topOfAtmosphereOutgoingFlux = fluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter;
        }
        state.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter[cellIndex] =
            topOfAtmosphereOutgoingFlux;
        state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = topOfAtmosphereOutgoingFlux;

        const double sensibleHeatConductance = computeBulkSensibleHeatConductanceWattsPerSquareMeterKelvin(
            atmosphereConfiguration,
            lowerColumnMass,
            upperColumnMass,
            gravity,
            lowerTemperature,
            0.0
        );
        state.atmosphereSurfaceSensibleHeatFluxWattsPerSquareMeter[cellIndex] =
            sensibleHeatConductance * (surfaceTemperature - lowerTemperature);

        totalAtmosphereMassKilograms += cellArea * totalColumnMass;
        totalLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
        totalUpperThermalEnergyJoules += cellArea * upperEnthalpy;
        totalAtmosphereSurfaceGeopotentialEnergyJoules +=
            cellArea * totalColumnMass * surfaceGeopotentialJoulesPerKilogram;
        totalTopOfAtmosphereRadiatedPowerWatts += cellArea * topOfAtmosphereOutgoingFlux;
    }

    state.initialTotalAtmosphereMassKilograms = totalAtmosphereMassKilograms;
    state.initialTotalLowerAtmosphereThermalEnergyJoules = totalLowerThermalEnergyJoules;
    state.initialTotalUpperAtmosphereThermalEnergyJoules = totalUpperThermalEnergyJoules;
    state.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules = totalAtmosphereSurfaceGeopotentialEnergyJoules;
    if (grid.totalSurfaceAreaSquareMeters > 0.0) {
        state.surfaceAtmosphericPressurePascals =
            (totalAtmosphereMassKilograms / grid.totalSurfaceAreaSquareMeters) * gravity;
    }
    initialRadiatedPowerWatts = totalTopOfAtmosphereRadiatedPowerWatts;
}

} // namespace derivean::simulation::planet
