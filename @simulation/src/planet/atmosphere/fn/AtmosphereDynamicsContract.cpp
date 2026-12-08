#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planet {

double computeAtmosphereAdiabaticIndexGamma(
    const PlanetAtmosphereConfiguration& configuration
) noexcept {
    const double poissonExponent = computeAtmospherePoissonExponent(configuration);
    if (poissonExponent <= 0.0 || poissonExponent >= 0.999) {
        return 1.4;
    }
    return 1.0 / (1.0 - poissonExponent);
}

double computeAtmosphereAcousticWaveSpeedMetersPerSecond(
    const PlanetAtmosphereConfiguration& configuration,
    double temperatureKelvin
) noexcept {
    const double specificGasConstant =
        computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(configuration);
    const double gamma = computeAtmosphereAdiabaticIndexGamma(configuration);
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    if (specificGasConstant <= 0.0 || clampedTemperature <= 0.0) {
        return 0.0;
    }
    return std::sqrt(gamma * specificGasConstant * clampedTemperature);
}

AtmosphereDynamicsSubstepSchedule computeAtmosphereDynamicsSubstepSchedule(
    const PlanetConfiguration& configuration,
    double minimumCellWidthMeters,
    double requestedStepDeltaSeconds,
    double referenceTemperatureKelvin
) noexcept {
    AtmosphereDynamicsSubstepSchedule schedule{};
    if (requestedStepDeltaSeconds <= 0.0 ||
        !configuration.physicsToggles.enablePlanetaryAtmosphere ||
        !configuration.atmosphereConfiguration.enableAtmosphericDynamics) {
        return schedule;
    }

    const PlanetAtmosphereConfiguration& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double effectiveTemperature = std::max(
        referenceTemperatureKelvin,
        std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0)
    );
    const double acousticWaveSpeed =
        computeAtmosphereAcousticWaveSpeedMetersPerSecond(atmosphereConfiguration, effectiveTemperature);
    const double windAllowance =
        std::max(atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond, 0.0);
    schedule.characteristicWaveSpeedMetersPerSecond = std::max(acousticWaveSpeed + windAllowance, 1.0);

    const double courantNumber = std::clamp(atmosphereConfiguration.maximumAtmosphereCourantNumber, 0.05, 0.49);
    const double effectiveCellWidth = std::max(minimumCellWidthMeters, 1.0);
    schedule.maximumSafeSubstepSeconds =
        courantNumber * effectiveCellWidth / schedule.characteristicWaveSpeedMetersPerSecond;

    const std::uint32_t maximumSubsteps = std::max(atmosphereConfiguration.maximumDynamicsSubstepsPerDispatch, 1U);
    const double rawSubstepCount = std::ceil(requestedStepDeltaSeconds / schedule.maximumSafeSubstepSeconds);
    const std::uint32_t clampedSubstepCount = static_cast<std::uint32_t>(
        std::clamp(rawSubstepCount, 1.0, static_cast<double>(maximumSubsteps))
    );
    schedule.substepCount = clampedSubstepCount;
    schedule.substepDeltaSeconds = requestedStepDeltaSeconds / static_cast<double>(clampedSubstepCount);
    return schedule;
}

double computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
    double columnMassKilogramsPerSquareMeter,
    double momentumComponentX,
    double momentumComponentY,
    double momentumComponentZ
) noexcept {
    if (columnMassKilogramsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const double momentumSquared =
        momentumComponentX * momentumComponentX +
        momentumComponentY * momentumComponentY +
        momentumComponentZ * momentumComponentZ;
    return 0.5 * momentumSquared / columnMassKilogramsPerSquareMeter;
}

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

    state.surfaceAtmosphericPressurePascals = 0.0;
    state.initialTotalAtmosphereMassKilograms = 0.0;
    state.initialTotalLowerAtmosphereThermalEnergyJoules = 0.0;
    state.initialTotalUpperAtmosphereThermalEnergyJoules = 0.0;
    state.initialTotalAtmosphereKineticEnergyJoules = 0.0;
    state.cumulativeOutgassedAtmosphereMassKilograms = 0.0;
    state.cumulativeOutgassedAtmosphereEnergyJoules = 0.0;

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
    double totalTopOfAtmosphereRadiatedPowerWatts = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double bedrockMeters = (cellIndex < state.bedrockElevationMeters.size())
            ? static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex]))
            : 0.0;
        const double fluidDepthMeters = (cellIndex < state.fluidDepthMeters.size())
            ? static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex]))
            : 0.0;
        const double surfaceElevationOffsetMeters = (bedrockMeters + fluidDepthMeters) - referenceDatumMeters;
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
    }

    state.initialTotalAtmosphereMassKilograms = totalAtmosphereMassKilograms;
    state.initialTotalLowerAtmosphereThermalEnergyJoules = totalLowerThermalEnergyJoules;
    state.initialTotalUpperAtmosphereThermalEnergyJoules = totalUpperThermalEnergyJoules;
    state.initialTotalAtmosphereKineticEnergyJoules = 0.0;
    if (grid.totalSurfaceAreaSquareMeters > 0.0) {
        state.surfaceAtmosphericPressurePascals =
            (totalAtmosphereMassKilograms / grid.totalSurfaceAreaSquareMeters) * gravity;
    }
    if (configuration.enableRadiativeCoolingToSpace) {
        state.lastInstantaneousRadiatedPowerWatts = totalTopOfAtmosphereRadiatedPowerWatts;
    }
}

} // namespace derivean::simulation::planet
