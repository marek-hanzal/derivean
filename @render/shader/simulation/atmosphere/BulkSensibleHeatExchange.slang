#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereEnergyAccounting.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"

// Ideal-gas near-surface air density rho_air = ((m_lower + m_upper) * g) / (R_d * max(T_lower, T_min, 1 K)).
float computeAtmosphereNearSurfaceAirDensityGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float surfaceGravityMetersPerSecondSquared,
    float specificGasConstantJoulesPerKilogramKelvin,
    float lowerLayerTemperatureKelvin,
    float minimumAtmosphereTemperatureKelvin
) {
    const float totalColumnMass =
        max(lowerLayerMassKilogramsPerSquareMeter, 0.0) + max(upperLayerMassKilogramsPerSquareMeter, 0.0);
    if (totalColumnMass <= 0.0 ||
        surfaceGravityMetersPerSecondSquared <= 0.0 ||
        specificGasConstantJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const float effectiveTemperatureKelvin =
        max(lowerLayerTemperatureKelvin, max(minimumAtmosphereTemperatureKelvin, 1.0));
    const float surfacePressurePascals = totalColumnMass * surfaceGravityMetersPerSecondSquared;
    return surfacePressurePascals /
           (specificGasConstantJoulesPerKilogramKelvin * effectiveTemperatureKelvin);
}

// Bulk aerodynamic sensible heat conductance k_H = rho_air * c_p * C_H * sqrt(|P_1 / m_1|^2 + U_min^2)
// [W/(m^2*K)] (Garratt 1992 Ch. 4-5 & 9). Vanishes identically when lowerLayerMass <= 0 or C_H <= 0.
float computeBulkSensibleHeatConductanceGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float3 lowerLayerMomentum,
    float lowerLayerTemperatureKelvin,
    float specificHeatCapacityJoulesPerKilogramKelvin,
    float specificGasConstantJoulesPerKilogramKelvin,
    float surfaceGravityMetersPerSecondSquared,
    float sensibleHeatTransferCoefficient,
    float minimumSurfaceWindSpeedMetersPerSecond,
    float minimumAtmosphereTemperatureKelvin
) {
    if (lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        sensibleHeatTransferCoefficient <= 0.0 ||
        specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const float nearSurfaceAirDensity = computeAtmosphereNearSurfaceAirDensityGpu(
        lowerLayerMassKilogramsPerSquareMeter,
        upperLayerMassKilogramsPerSquareMeter,
        surfaceGravityMetersPerSecondSquared,
        specificGasConstantJoulesPerKilogramKelvin,
        lowerLayerTemperatureKelvin,
        minimumAtmosphereTemperatureKelvin
    );
    const float3 lowerLayerVelocity = lowerLayerMomentum / lowerLayerMassKilogramsPerSquareMeter;
    const float clampedMinimumWindSpeed = max(minimumSurfaceWindSpeedMetersPerSecond, 0.0);
    const float effectiveWindSpeed = sqrt(
        dot(lowerLayerVelocity, lowerLayerVelocity) + clampedMinimumWindSpeed * clampedMinimumWindSpeed
    );
    return nearSurfaceAirDensity *
           specificHeatCapacityJoulesPerKilogramKelvin *
           sensibleHeatTransferCoefficient *
           effectiveWindSpeed;
}

// Exact closed-form exponential bulk sensible heat exchange (Garratt 1992) when radiation is disabled,
// conserving rho_s * c_p,s * delta(h * theta) + delta(E_lower) == 0 to full 48-bit precision.
void applyClosedFormSensibleHeatExchangeGpu(
    float sensibleHeatConductanceWattsPerSquareMeterKelvin,
    float surfaceTemperatureKelvin,
    float surfaceTemperatureDerivativeWithRespectToSpecificEnthalpy,
    float surfaceFluidDepthMeters,
    float surfaceReferenceDensityKilogramsPerCubicMeter,
    float surfaceSpecificHeatCapacityJoulesPerKilogramKelvin,
    float surfaceInverseVolumetricHeatCapacity,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    float lowerLayerHeatCapacityJoulesPerSquareMeterKelvin,
    float lowerLayerTemperatureKelvin,
    float minimumLowerLayerEnthalpy,
    float maximumLowerLayerEnthalpy,
    float deltaSeconds,
    inout float surfaceEnthalpyHigh,
    inout float surfaceEnthalpyLow,
    inout float lowerLayerEnthalpyHigh,
    inout float lowerLayerEnthalpyLow
) {
    if (deltaSeconds <= 0.0 ||
        sensibleHeatConductanceWattsPerSquareMeterKelvin <= 0.0 ||
        surfaceFluidDepthMeters <= 0.0 ||
        surfaceInverseVolumetricHeatCapacity <= 0.0 ||
        lowerLayerHeatCapacityJoulesPerSquareMeterKelvin <= 0.0) {
        return;
    }
    const float temperatureDifferenceKelvin = surfaceTemperatureKelvin - lowerLayerTemperatureKelvin;
    if (temperatureDifferenceKelvin == 0.0) {
        return;
    }

    float requestedSurfaceToLowerJoules = 0.0;
    if (surfaceTemperatureDerivativeWithRespectToSpecificEnthalpy <= 0.0) {
        // Isothermal phase plateau: surface temperature stays fixed while latent heat exchanges.
        const float decayArgument =
            (sensibleHeatConductanceWattsPerSquareMeterKelvin * deltaSeconds) /
            lowerLayerHeatCapacityJoulesPerSquareMeterKelvin;
        requestedSurfaceToLowerJoules =
            lowerLayerHeatCapacityJoulesPerSquareMeterKelvin *
            temperatureDifferenceKelvin *
            computeOneMinusExpMinusXGpu(decayArgument);
    } else {
        const float surfaceVolumetricHeatCapacity =
            surfaceReferenceDensityKilogramsPerCubicMeter * surfaceSpecificHeatCapacityJoulesPerKilogramKelvin;
        const float surfaceEffectiveHeatCapacity =
            (surfaceVolumetricHeatCapacity * surfaceFluidDepthMeters) /
            surfaceTemperatureDerivativeWithRespectToSpecificEnthalpy;
        const float harmonicHeatCapacity =
            (surfaceEffectiveHeatCapacity * lowerLayerHeatCapacityJoulesPerSquareMeterKelvin) /
            (surfaceEffectiveHeatCapacity + lowerLayerHeatCapacityJoulesPerSquareMeterKelvin);
        const float decayArgument =
            (sensibleHeatConductanceWattsPerSquareMeterKelvin * deltaSeconds) / harmonicHeatCapacity;
        requestedSurfaceToLowerJoules =
            harmonicHeatCapacity * temperatureDifferenceKelvin * computeOneMinusExpMinusXGpu(decayArgument);
    }

    const float maximumSurfaceDropEnthalpy = max(0.0, (surfaceEnthalpyHigh - minimumSurfaceEnthalpy) + surfaceEnthalpyLow);
    const float maximumSurfaceGainEnthalpy = max(0.0, (maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow);
    const float maximumLowerDropJoules = max(0.0, (lowerLayerEnthalpyHigh - minimumLowerLayerEnthalpy) + lowerLayerEnthalpyLow);
    const float maximumLowerGainJoules = max(0.0, (maximumLowerLayerEnthalpy - lowerLayerEnthalpyHigh) - lowerLayerEnthalpyLow);

    const float requestedSurfaceDepthDeltaTheta = -requestedSurfaceToLowerJoules * surfaceInverseVolumetricHeatCapacity;
    const float maximumSurfaceDropFromLower = maximumLowerGainJoules * surfaceInverseVolumetricHeatCapacity;
    const float maximumSurfaceGainFromLower = maximumLowerDropJoules * surfaceInverseVolumetricHeatCapacity;

    const float appliedSurfaceDepthDeltaTheta = clamp(
        requestedSurfaceDepthDeltaTheta,
        -min(maximumSurfaceDropEnthalpy, maximumSurfaceDropFromLower),
        min(maximumSurfaceGainEnthalpy, maximumSurfaceGainFromLower)
    );
    if (appliedSurfaceDepthDeltaTheta == 0.0) {
        return;
    }

    addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, appliedSurfaceDepthDeltaTheta);
    float exactSurfaceEnergyChangeHigh = 0.0;
    float exactSurfaceEnergyChangeLow = 0.0;
    convertSurfaceDepthDeltaThetaToJoulesExactGpu(
        appliedSurfaceDepthDeltaTheta,
        surfaceReferenceDensityKilogramsPerCubicMeter,
        surfaceSpecificHeatCapacityJoulesPerKilogramKelvin,
        exactSurfaceEnergyChangeHigh,
        exactSurfaceEnergyChangeLow
    );
    addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, -exactSurfaceEnergyChangeHigh);
    if (exactSurfaceEnergyChangeLow != 0.0) {
        addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, -exactSurfaceEnergyChangeLow);
    }
}
