#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

namespace {

double computeStefanBoltzmannFluxAnomalyWattsPerSquareMeter(
    double temperatureKelvin,
    double spaceBackgroundTemperatureKelvin
) noexcept {
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    const double clampedSpaceTemperature = std::max(spaceBackgroundTemperatureKelvin, 0.0);
    const double temperatureDifference = clampedTemperature - clampedSpaceTemperature;
    const double temperatureSum = clampedTemperature + clampedSpaceTemperature;
    const double squaredSum =
        clampedTemperature * clampedTemperature + clampedSpaceTemperature * clampedSpaceTemperature;
    return material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
           temperatureDifference * temperatureSum * squaredSum;
}

double computeTemperatureFromBlackbodyFluxKelvin(double blackbodyFluxWattsPerSquareMeter) noexcept {
    const double clampedFlux = std::max(blackbodyFluxWattsPerSquareMeter, 0.0);
    if (clampedFlux <= 0.0) {
        return 0.0;
    }
    const double fourthPowerTemperature =
        clampedFlux / material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    return std::sqrt(std::sqrt(fourthPowerTemperature));
}

} // namespace

TwoLayerOpticalProperties evaluateTwoLayerOpticalProperties(
    const PlanetAtmosphereConfiguration& configuration,
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared
) noexcept {
    TwoLayerOpticalProperties properties{};
    const double clampedLowerMass = std::max(lowerLayerMassKilogramsPerSquareMeter, 0.0);
    const double clampedUpperMass = std::max(upperLayerMassKilogramsPerSquareMeter, 0.0);
    const double longwaveAbsorptionCoefficient = computeAtmosphereLongwaveMassAbsorptionCoefficient(
        configuration, surfaceGravityMetersPerSecondSquared
    );
    const double shortwaveAbsorptionCoefficient = computeAtmosphereShortwaveMassAbsorptionCoefficient(
        configuration, surfaceGravityMetersPerSecondSquared
    );

    properties.lowerLayerLongwaveOpticalDepth = longwaveAbsorptionCoefficient * clampedLowerMass;
    properties.upperLayerLongwaveOpticalDepth = longwaveAbsorptionCoefficient * clampedUpperMass;
    properties.lowerLayerLongwaveTransmittance = std::exp(-properties.lowerLayerLongwaveOpticalDepth);
    properties.upperLayerLongwaveTransmittance = std::exp(-properties.upperLayerLongwaveOpticalDepth);
    properties.lowerLayerLongwaveEmissivity = -std::expm1(-properties.lowerLayerLongwaveOpticalDepth);
    properties.upperLayerLongwaveEmissivity = -std::expm1(-properties.upperLayerLongwaveOpticalDepth);

    properties.lowerLayerShortwaveOpticalDepth = shortwaveAbsorptionCoefficient * clampedLowerMass;
    properties.upperLayerShortwaveOpticalDepth = shortwaveAbsorptionCoefficient * clampedUpperMass;
    properties.lowerLayerShortwaveTransmittance = std::exp(-properties.lowerLayerShortwaveOpticalDepth);
    properties.upperLayerShortwaveTransmittance = std::exp(-properties.upperLayerShortwaveOpticalDepth);
    properties.lowerLayerShortwaveAbsorptivity = -std::expm1(-properties.lowerLayerShortwaveOpticalDepth);
    properties.upperLayerShortwaveAbsorptivity = -std::expm1(-properties.upperLayerShortwaveOpticalDepth);
    return properties;
}

TwoLayerRadiativeFluxes evaluateTwoLayerGreyRadiativeFluxes(
    const TwoLayerOpticalProperties& opticalProperties,
    double surfaceThermalEmissivity,
    double surfaceSolarAlbedo,
    double incidentSolarFluxWattsPerSquareMeter,
    double surfaceTemperatureKelvin,
    double lowerLayerTemperatureKelvin,
    double upperLayerTemperatureKelvin,
    double spaceBackgroundTemperatureKelvin
) noexcept {
    TwoLayerRadiativeFluxes fluxes{};

    // Shortwave two-stream absorption: downward direct beam + upward surface-reflected beam.
    const double incidentShortwave = std::max(incidentSolarFluxWattsPerSquareMeter, 0.0);
    const double clampedAlbedo = std::clamp(surfaceSolarAlbedo, 0.0, 1.0);
    const double downwardInterfaceShortwave =
        opticalProperties.upperLayerShortwaveTransmittance * incidentShortwave;
    const double downwardSurfaceShortwave =
        opticalProperties.lowerLayerShortwaveTransmittance * downwardInterfaceShortwave;
    const double surfaceReflectedShortwave = clampedAlbedo * downwardSurfaceShortwave;
    const double upwardInterfaceShortwave =
        opticalProperties.lowerLayerShortwaveTransmittance * surfaceReflectedShortwave;

    fluxes.surfaceAbsorbedShortwaveWattsPerSquareMeter = (1.0 - clampedAlbedo) * downwardSurfaceShortwave;
    fluxes.lowerLayerAbsorbedShortwaveWattsPerSquareMeter =
        opticalProperties.lowerLayerShortwaveAbsorptivity * (downwardInterfaceShortwave + surfaceReflectedShortwave);
    fluxes.upperLayerAbsorbedShortwaveWattsPerSquareMeter =
        opticalProperties.upperLayerShortwaveAbsorptivity * (incidentShortwave + upwardInterfaceShortwave);
    fluxes.topOfAtmosphereAbsorbedShortwaveWattsPerSquareMeter =
        fluxes.surfaceAbsorbedShortwaveWattsPerSquareMeter +
        fluxes.lowerLayerAbsorbedShortwaveWattsPerSquareMeter +
        fluxes.upperLayerAbsorbedShortwaveWattsPerSquareMeter;
    fluxes.topOfAtmosphereReflectedShortwaveWattsPerSquareMeter =
        opticalProperties.upperLayerShortwaveTransmittance * upwardInterfaceShortwave;

    // Longwave two-stream exchange with Kirchhoff surface reflection in background-anomaly form.
    const double clampedSurfaceEmissivity = std::clamp(surfaceThermalEmissivity, 0.0, 1.0);
    const double surfaceBlackbodyAnomaly =
        computeStefanBoltzmannFluxAnomalyWattsPerSquareMeter(surfaceTemperatureKelvin, spaceBackgroundTemperatureKelvin);
    const double lowerBlackbodyAnomaly =
        computeStefanBoltzmannFluxAnomalyWattsPerSquareMeter(lowerLayerTemperatureKelvin, spaceBackgroundTemperatureKelvin);
    const double upperBlackbodyAnomaly =
        computeStefanBoltzmannFluxAnomalyWattsPerSquareMeter(upperLayerTemperatureKelvin, spaceBackgroundTemperatureKelvin);

    const double lowerTransmittance = opticalProperties.lowerLayerLongwaveTransmittance;
    const double upperTransmittance = opticalProperties.upperLayerLongwaveTransmittance;
    const double lowerEmissivity = opticalProperties.lowerLayerLongwaveEmissivity;
    const double upperEmissivity = opticalProperties.upperLayerLongwaveEmissivity;

    fluxes.interfaceDownwardLongwaveAnomalyWattsPerSquareMeter = upperEmissivity * upperBlackbodyAnomaly;
    fluxes.surfaceDownwardLongwaveAnomalyWattsPerSquareMeter =
        lowerTransmittance * fluxes.interfaceDownwardLongwaveAnomalyWattsPerSquareMeter +
        lowerEmissivity * lowerBlackbodyAnomaly;
    fluxes.surfaceUpwardLongwaveAnomalyWattsPerSquareMeter =
        clampedSurfaceEmissivity * surfaceBlackbodyAnomaly +
        (1.0 - clampedSurfaceEmissivity) * fluxes.surfaceDownwardLongwaveAnomalyWattsPerSquareMeter;
    fluxes.interfaceUpwardLongwaveAnomalyWattsPerSquareMeter =
        lowerTransmittance * fluxes.surfaceUpwardLongwaveAnomalyWattsPerSquareMeter +
        lowerEmissivity * lowerBlackbodyAnomaly;
    fluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter =
        upperTransmittance * fluxes.interfaceUpwardLongwaveAnomalyWattsPerSquareMeter +
        upperEmissivity * upperBlackbodyAnomaly;

    fluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter =
        clampedSurfaceEmissivity *
        (fluxes.surfaceDownwardLongwaveAnomalyWattsPerSquareMeter - surfaceBlackbodyAnomaly);
    fluxes.lowerLayerNetLongwaveHeatingWattsPerSquareMeter =
        lowerEmissivity *
        (fluxes.surfaceUpwardLongwaveAnomalyWattsPerSquareMeter +
         fluxes.interfaceDownwardLongwaveAnomalyWattsPerSquareMeter -
         2.0 * lowerBlackbodyAnomaly);
    fluxes.upperLayerNetLongwaveHeatingWattsPerSquareMeter =
        upperEmissivity *
        (fluxes.interfaceUpwardLongwaveAnomalyWattsPerSquareMeter - 2.0 * upperBlackbodyAnomaly);
    return fluxes;
}

TwoLayerRadiativeEquilibrium computeAnalyticTwoLayerRadiativeEquilibrium(
    const TwoLayerOpticalProperties& opticalProperties,
    double surfaceThermalEmissivity,
    double surfaceSolarAlbedo,
    double incidentSolarFluxWattsPerSquareMeter,
    double spaceBackgroundTemperatureKelvin
) noexcept {
    TwoLayerRadiativeEquilibrium equilibrium{};
    const double clampedSpaceTemperature = std::max(spaceBackgroundTemperatureKelvin, 0.0);
    const double spaceBlackbodyFlux =
        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        clampedSpaceTemperature * clampedSpaceTemperature * clampedSpaceTemperature * clampedSpaceTemperature;

    const TwoLayerRadiativeFluxes shortwaveFluxes = evaluateTwoLayerGreyRadiativeFluxes(
        opticalProperties,
        surfaceThermalEmissivity,
        surfaceSolarAlbedo,
        incidentSolarFluxWattsPerSquareMeter,
        clampedSpaceTemperature,
        clampedSpaceTemperature,
        clampedSpaceTemperature,
        clampedSpaceTemperature
    );
    const double surfaceShortwave = shortwaveFluxes.surfaceAbsorbedShortwaveWattsPerSquareMeter;
    const double lowerShortwave = shortwaveFluxes.lowerLayerAbsorbedShortwaveWattsPerSquareMeter;
    const double upperShortwave = shortwaveFluxes.upperLayerAbsorbedShortwaveWattsPerSquareMeter;
    const double totalAbsorbedShortwave = shortwaveFluxes.topOfAtmosphereAbsorbedShortwaveWattsPerSquareMeter;

    const double lowerEmissivity = opticalProperties.lowerLayerLongwaveEmissivity;
    const double upperEmissivity = opticalProperties.upperLayerLongwaveEmissivity;
    const double clampedSurfaceEmissivity = std::clamp(surfaceThermalEmissivity, 0.0, 1.0);

    double upperBlackbodyAnomaly = 0.0;
    double interfaceDownwardAnomaly = 0.0;
    if (upperEmissivity > 0.0) {
        const double upperDenominator = 2.0 - upperEmissivity;
        upperBlackbodyAnomaly =
            totalAbsorbedShortwave / upperDenominator +
            ((1.0 - upperEmissivity) / (upperEmissivity * upperDenominator)) * upperShortwave;
        interfaceDownwardAnomaly = upperEmissivity * upperBlackbodyAnomaly;
    }

    double lowerBlackbodyAnomaly = 0.0;
    double surfaceDownwardAnomaly = interfaceDownwardAnomaly;
    if (lowerEmissivity > 0.0) {
        const double lowerDenominator = 2.0 - lowerEmissivity;
        lowerBlackbodyAnomaly =
            interfaceDownwardAnomaly +
            (surfaceShortwave + lowerShortwave) / lowerDenominator +
            ((1.0 - lowerEmissivity) / (lowerEmissivity * lowerDenominator)) * lowerShortwave;
        surfaceDownwardAnomaly =
            interfaceDownwardAnomaly + (lowerEmissivity * surfaceShortwave + lowerShortwave) / lowerDenominator;
    }

    const double surfaceBlackbodyAnomaly =
        (clampedSurfaceEmissivity > 0.0)
            ? (surfaceDownwardAnomaly + surfaceShortwave / clampedSurfaceEmissivity)
            : 0.0;

    equilibrium.upperLayerTemperatureKelvin =
        computeTemperatureFromBlackbodyFluxKelvin(spaceBlackbodyFlux + upperBlackbodyAnomaly);
    equilibrium.lowerLayerTemperatureKelvin =
        computeTemperatureFromBlackbodyFluxKelvin(spaceBlackbodyFlux + lowerBlackbodyAnomaly);
    equilibrium.surfaceTemperatureKelvin =
        computeTemperatureFromBlackbodyFluxKelvin(spaceBlackbodyFlux + surfaceBlackbodyAnomaly);
    equilibrium.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter = totalAbsorbedShortwave;
    return equilibrium;
}

} // namespace derivean::simulation::planet
