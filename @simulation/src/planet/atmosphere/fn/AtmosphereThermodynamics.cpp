#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"

#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

double computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(
    const PlanetAtmosphereConfiguration& configuration
) noexcept {
    if (configuration.molarMassKilogramsPerMole <= 0.0) {
        return 0.0;
    }
    return material::universalGasConstantJoulesPerMoleKelvin / configuration.molarMassKilogramsPerMole;
}

double computeAtmospherePoissonExponent(
    const PlanetAtmosphereConfiguration& configuration
) noexcept {
    if (configuration.specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const double specificGasConstant = computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(configuration);
    return specificGasConstant / configuration.specificHeatCapacityJoulesPerKilogramKelvin;
}

double computeAtmosphereReferenceColumnMassKilogramsPerSquareMeter(
    const PlanetAtmosphereConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept {
    if (surfaceGravityMetersPerSecondSquared <= 0.0 ||
        configuration.opticalDepthReferenceSurfacePressurePascals <= 0.0) {
        return 0.0;
    }
    return configuration.opticalDepthReferenceSurfacePressurePascals / surfaceGravityMetersPerSecondSquared;
}

double computeAtmosphereLongwaveMassAbsorptionCoefficient(
    const PlanetAtmosphereConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept {
    const double referenceColumnMass = computeAtmosphereReferenceColumnMassKilogramsPerSquareMeter(
        configuration, surfaceGravityMetersPerSecondSquared
    );
    if (referenceColumnMass <= 0.0) {
        return 0.0;
    }
    const double fluxOpticalDepth =
        std::max(0.0, configuration.longwaveDiffusivityFactor) * std::max(0.0, configuration.longwaveOpticalDepth);
    return fluxOpticalDepth / referenceColumnMass;
}

double computeAtmosphereShortwaveMassAbsorptionCoefficient(
    const PlanetAtmosphereConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept {
    const double referenceColumnMass = computeAtmosphereReferenceColumnMassKilogramsPerSquareMeter(
        configuration, surfaceGravityMetersPerSecondSquared
    );
    if (referenceColumnMass <= 0.0) {
        return 0.0;
    }
    return std::max(0.0, configuration.shortwaveOpticalDepth) / referenceColumnMass;
}

double computeAtmosphereExnerPressureRatio(
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double poissonExponent
) noexcept {
    if (lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        upperLayerMassKilogramsPerSquareMeter <= 0.0 ||
        poissonExponent <= 0.0) {
        return 1.0;
    }
    const double pressureRatio =
        upperLayerMassKilogramsPerSquareMeter /
        (lowerLayerMassKilogramsPerSquareMeter + 2.0 * upperLayerMassKilogramsPerSquareMeter);
    return std::pow(pressureRatio, poissonExponent);
}

double computeAtmosphereNearSurfaceAirDensityKilogramsPerCubicMeter(
    double totalColumnMassKilogramsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared,
    double specificGasConstantJoulesPerKilogramKelvin,
    double lowerLayerTemperatureKelvin,
    double minimumAtmosphereTemperatureKelvin
) noexcept {
    if (totalColumnMassKilogramsPerSquareMeter <= 0.0 ||
        surfaceGravityMetersPerSecondSquared <= 0.0 ||
        specificGasConstantJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const double effectiveTemperatureKelvin =
        std::max(lowerLayerTemperatureKelvin, std::max(minimumAtmosphereTemperatureKelvin, 1.0));
    const double surfacePressurePascals = totalColumnMassKilogramsPerSquareMeter * surfaceGravityMetersPerSecondSquared;
    return surfacePressurePascals / (specificGasConstantJoulesPerKilogramKelvin * effectiveTemperatureKelvin);
}

double computeBulkSensibleHeatConductanceWattsPerSquareMeterKelvin(
    const PlanetAtmosphereConfiguration& configuration,
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared,
    double lowerLayerTemperatureKelvin,
    double lowerLayerWindSpeedMetersPerSecond
) noexcept {
    if (lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        configuration.sensibleHeatTransferCoefficient <= 0.0 ||
        configuration.specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const double totalColumnMass =
        lowerLayerMassKilogramsPerSquareMeter + std::max(upperLayerMassKilogramsPerSquareMeter, 0.0);
    const double specificGasConstant = computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(configuration);
    const double nearSurfaceAirDensity = computeAtmosphereNearSurfaceAirDensityKilogramsPerCubicMeter(
        totalColumnMass,
        surfaceGravityMetersPerSecondSquared,
        specificGasConstant,
        lowerLayerTemperatureKelvin,
        configuration.minimumAtmosphereTemperatureKelvin
    );
    const double effectiveWindSpeed = std::hypot(
        lowerLayerWindSpeedMetersPerSecond,
        std::max(configuration.minimumSurfaceWindSpeedMetersPerSecond, 0.0)
    );
    return nearSurfaceAirDensity *
           configuration.specificHeatCapacityJoulesPerKilogramKelvin *
           configuration.sensibleHeatTransferCoefficient *
           effectiveWindSpeed;
}

DryConvectiveNeutralState computeDryConvectiveNeutralState(
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double lowerLayerTemperatureKelvin,
    double upperLayerTemperatureKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double poissonExponent
) noexcept {
    DryConvectiveNeutralState neutralState{};
    neutralState.exnerPressureRatio = computeAtmosphereExnerPressureRatio(
        lowerLayerMassKilogramsPerSquareMeter,
        upperLayerMassKilogramsPerSquareMeter,
        poissonExponent
    );
    neutralState.neutralLowerLayerTemperatureKelvin = lowerLayerTemperatureKelvin;
    neutralState.neutralUpperLayerTemperatureKelvin = upperLayerTemperatureKelvin;

    if (lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        upperLayerMassKilogramsPerSquareMeter <= 0.0 ||
        specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return neutralState;
    }

    const double temperatureExcessKelvin =
        neutralState.exnerPressureRatio * lowerLayerTemperatureKelvin - upperLayerTemperatureKelvin;
    if (temperatureExcessKelvin <= 0.0) {
        return neutralState;
    }

    const double weightedMassDenominator =
        lowerLayerMassKilogramsPerSquareMeter +
        upperLayerMassKilogramsPerSquareMeter * neutralState.exnerPressureRatio;
    neutralState.isConvectivelyUnstable = true;
    neutralState.neutralLowerLayerTemperatureKelvin =
        (lowerLayerMassKilogramsPerSquareMeter * lowerLayerTemperatureKelvin +
         upperLayerMassKilogramsPerSquareMeter * upperLayerTemperatureKelvin) /
        weightedMassDenominator;
    neutralState.neutralUpperLayerTemperatureKelvin =
        neutralState.exnerPressureRatio * neutralState.neutralLowerLayerTemperatureKelvin;
    neutralState.equilibriumEnergyTransferLowerToUpperJoulesPerSquareMeter =
        specificHeatCapacityJoulesPerKilogramKelvin *
        (lowerLayerMassKilogramsPerSquareMeter * upperLayerMassKilogramsPerSquareMeter * temperatureExcessKelvin) /
        weightedMassDenominator;
    return neutralState;
}

} // namespace derivean::simulation::planet
