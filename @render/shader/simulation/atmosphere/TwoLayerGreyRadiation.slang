#pragma once

#include "simulation/interior/StableExponentialAndLogarithm.slang"
#include "simulation/radiation/RadiativeEquilibrium.slang"

// Two-stream grey broadband optical properties for the 2-layer dry atmosphere (Pierrehumbert 2010 Ch. 3-4).
struct TwoLayerOpticalPropertiesGpu {
    float lowerLayerLongwaveTransmittance;
    float upperLayerLongwaveTransmittance;
    float lowerLayerLongwaveEmissivity;
    float upperLayerLongwaveEmissivity;
    float lowerLayerShortwaveTransmittance;
    float upperLayerShortwaveTransmittance;
    float lowerLayerShortwaveAbsorptivity;
    float upperLayerShortwaveAbsorptivity;
};

struct TwoLayerShortwaveAbsorptionGpu {
    float surfaceAbsorbedShortwaveWattsPerSquareMeter;
    float lowerLayerAbsorbedShortwaveWattsPerSquareMeter;
    float upperLayerAbsorbedShortwaveWattsPerSquareMeter;
    float topOfAtmosphereAbsorbedShortwaveWattsPerSquareMeter;
};

struct TwoLayerLongwaveFluxesGpu {
    float surfaceNetLongwaveHeatingWattsPerSquareMeter;
    float lowerLayerNetLongwaveHeatingWattsPerSquareMeter;
    float upperLayerNetLongwaveHeatingWattsPerSquareMeter;
    float topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter;
};

// Cancellation-free Stefan-Boltzmann anomaly sigma * (T^4 - T_space^4) (Sterbenz 1974; Higham 2002).
float computeStefanBoltzmannFluxAnomalyGpu(
    float temperatureKelvin,
    float spaceBackgroundTemperatureKelvin
) {
    const float clampedTemperature = max(temperatureKelvin, 0.0);
    const float clampedSpaceTemperature = max(spaceBackgroundTemperatureKelvin, 0.0);
    const float temperatureDifference = clampedTemperature - clampedSpaceTemperature;
    if (temperatureDifference == 0.0) {
        return 0.0;
    }
    const float temperatureSum = clampedTemperature + clampedSpaceTemperature;
    const float sumOfSquares =
        clampedTemperature * clampedTemperature + clampedSpaceTemperature * clampedSpaceTemperature;
    return kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
           ((temperatureDifference * temperatureSum) * sumOfSquares);
}

// Evaluates sigma * ((T_0 + deltaT)^4 - T_space^4) without cancelling small live-step deltaT into T_0.
float computeStefanBoltzmannFluxAnomalyWithDeltaGpu(
    float baseTemperatureKelvin,
    float deltaTemperatureKelvin,
    float spaceBackgroundTemperatureKelvin
) {
    const float clampedBaseTemperature = max(baseTemperatureKelvin, 0.0);
    if (abs(deltaTemperatureKelvin) < 0.25 * max(clampedBaseTemperature, 1.0)) {
        const float baseAnomaly = computeStefanBoltzmannFluxAnomalyGpu(
            clampedBaseTemperature, spaceBackgroundTemperatureKelvin
        );
        const float baseSquared = clampedBaseTemperature * clampedBaseTemperature;
        const float polynomialIncrement =
            4.0 * baseSquared * clampedBaseTemperature +
            deltaTemperatureKelvin *
                (6.0 * baseSquared +
                 deltaTemperatureKelvin * (4.0 * clampedBaseTemperature + deltaTemperatureKelvin));
        return baseAnomaly +
               kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                   (deltaTemperatureKelvin * polynomialIncrement);
    }
    return computeStefanBoltzmannFluxAnomalyGpu(
        max(clampedBaseTemperature + deltaTemperatureKelvin, 0.0),
        spaceBackgroundTemperatureKelvin
    );
}

void computeTransmittanceAndEmissivityPairGpu(
    float opticalDepth,
    out float transmittanceOut,
    out float emissivityOut
) {
    const float clampedOpticalDepth = max(opticalDepth, 0.0);
    if (clampedOpticalDepth <= 0.0) {
        transmittanceOut = 1.0;
        emissivityOut = 0.0;
        return;
    }
    if (clampedOpticalDepth < 0.0625) {
        emissivityOut = clamp(computeOneMinusExpMinusXGpu(clampedOpticalDepth), 0.0, 1.0);
        transmittanceOut = 1.0 - emissivityOut;
        return;
    }
    transmittanceOut = clamp(exp(-clampedOpticalDepth), 0.0, 1.0);
    emissivityOut = 1.0 - transmittanceOut;
}

TwoLayerOpticalPropertiesGpu evaluateTwoLayerOpticalPropertiesGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float longwaveMassAbsorptionCoefficient,
    float shortwaveMassAbsorptionCoefficient
) {
    TwoLayerOpticalPropertiesGpu opticalProperties;
    const float clampedLowerMass = max(lowerLayerMassKilogramsPerSquareMeter, 0.0);
    const float clampedUpperMass = max(upperLayerMassKilogramsPerSquareMeter, 0.0);
    const float clampedLongwaveCoefficient = max(longwaveMassAbsorptionCoefficient, 0.0);
    const float clampedShortwaveCoefficient = max(shortwaveMassAbsorptionCoefficient, 0.0);

    computeTransmittanceAndEmissivityPairGpu(
        clampedLongwaveCoefficient * clampedLowerMass,
        opticalProperties.lowerLayerLongwaveTransmittance,
        opticalProperties.lowerLayerLongwaveEmissivity
    );
    computeTransmittanceAndEmissivityPairGpu(
        clampedLongwaveCoefficient * clampedUpperMass,
        opticalProperties.upperLayerLongwaveTransmittance,
        opticalProperties.upperLayerLongwaveEmissivity
    );
    computeTransmittanceAndEmissivityPairGpu(
        clampedShortwaveCoefficient * clampedLowerMass,
        opticalProperties.lowerLayerShortwaveTransmittance,
        opticalProperties.lowerLayerShortwaveAbsorptivity
    );
    computeTransmittanceAndEmissivityPairGpu(
        clampedShortwaveCoefficient * clampedUpperMass,
        opticalProperties.upperLayerShortwaveTransmittance,
        opticalProperties.upperLayerShortwaveAbsorptivity
    );
    return opticalProperties;
}

// Two-pass grey shortwave absorption (downward direct beam + upward surface-reflected beam).
TwoLayerShortwaveAbsorptionGpu evaluateTwoLayerShortwaveAbsorptionGpu(
    TwoLayerOpticalPropertiesGpu opticalProperties,
    float surfaceSolarAlbedo,
    float incidentSolarFluxWattsPerSquareMeter
) {
    TwoLayerShortwaveAbsorptionGpu absorption;
    const float incidentShortwave = max(incidentSolarFluxWattsPerSquareMeter, 0.0);
    const float clampedAlbedo = clamp(surfaceSolarAlbedo, 0.0, 1.0);
    const float downwardInterfaceShortwave =
        opticalProperties.upperLayerShortwaveTransmittance * incidentShortwave;
    const float downwardSurfaceShortwave =
        opticalProperties.lowerLayerShortwaveTransmittance * downwardInterfaceShortwave;
    const float surfaceReflectedShortwave = clampedAlbedo * downwardSurfaceShortwave;
    const float upwardInterfaceShortwave =
        opticalProperties.lowerLayerShortwaveTransmittance * surfaceReflectedShortwave;

    absorption.surfaceAbsorbedShortwaveWattsPerSquareMeter = (1.0 - clampedAlbedo) * downwardSurfaceShortwave;
    absorption.lowerLayerAbsorbedShortwaveWattsPerSquareMeter =
        opticalProperties.lowerLayerShortwaveAbsorptivity *
        (downwardInterfaceShortwave + surfaceReflectedShortwave);
    absorption.upperLayerAbsorbedShortwaveWattsPerSquareMeter =
        opticalProperties.upperLayerShortwaveAbsorptivity *
        (incidentShortwave + upwardInterfaceShortwave);
    absorption.topOfAtmosphereAbsorbedShortwaveWattsPerSquareMeter =
        absorption.surfaceAbsorbedShortwaveWattsPerSquareMeter +
        absorption.lowerLayerAbsorbedShortwaveWattsPerSquareMeter +
        absorption.upperLayerAbsorbedShortwaveWattsPerSquareMeter;
    return absorption;
}

// Two-stream grey longwave exchange with Kirchhoff surface reflection in space-background anomaly form
// (Pierrehumbert 2010 Ch. 3-4). Guarantees exact vacuum reduction and isothermal Second-Law equilibrium.
TwoLayerLongwaveFluxesGpu evaluateTwoLayerLongwaveFluxesFromAnomaliesGpu(
    TwoLayerOpticalPropertiesGpu opticalProperties,
    float surfaceThermalEmissivity,
    float surfaceBlackbodyAnomaly,
    float lowerBlackbodyAnomaly,
    float upperBlackbodyAnomaly
) {
    TwoLayerLongwaveFluxesGpu fluxes;
    const float clampedSurfaceEmissivity = clamp(surfaceThermalEmissivity, 0.0, 1.0);
    const float lowerTransmittance = opticalProperties.lowerLayerLongwaveTransmittance;
    const float upperTransmittance = opticalProperties.upperLayerLongwaveTransmittance;
    const float lowerEmissivity = opticalProperties.lowerLayerLongwaveEmissivity;
    const float upperEmissivity = opticalProperties.upperLayerLongwaveEmissivity;

    const float interfaceDownwardAnomaly = upperEmissivity * upperBlackbodyAnomaly;
    const float surfaceDownwardAnomaly =
        lowerTransmittance * interfaceDownwardAnomaly + lowerEmissivity * lowerBlackbodyAnomaly;
    const float surfaceUpwardAnomaly =
        clampedSurfaceEmissivity * surfaceBlackbodyAnomaly +
        (1.0 - clampedSurfaceEmissivity) * surfaceDownwardAnomaly;
    const float interfaceUpwardAnomaly =
        lowerTransmittance * surfaceUpwardAnomaly + lowerEmissivity * lowerBlackbodyAnomaly;

    fluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter =
        upperTransmittance * interfaceUpwardAnomaly + upperEmissivity * upperBlackbodyAnomaly;
    fluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter =
        clampedSurfaceEmissivity * (surfaceDownwardAnomaly - surfaceBlackbodyAnomaly);
    fluxes.lowerLayerNetLongwaveHeatingWattsPerSquareMeter =
        lowerEmissivity * (surfaceUpwardAnomaly + interfaceDownwardAnomaly - 2.0 * lowerBlackbodyAnomaly);
    fluxes.upperLayerNetLongwaveHeatingWattsPerSquareMeter =
        upperEmissivity * (interfaceUpwardAnomaly - 2.0 * upperBlackbodyAnomaly);
    return fluxes;
}

// Exact symmetric M-matrix (-dQ_longwave / dB) with respect to blackbody anomalies (B_s, B_1, B_2).
void computeTwoLayerLongwaveNegativeBlackbodyJacobianGpu(
    TwoLayerOpticalPropertiesGpu opticalProperties,
    float surfaceThermalEmissivity,
    out float3 surfaceRowOut,
    out float3 lowerRowOut,
    out float3 upperRowOut
) {
    const float clampedSurfaceEmissivity = clamp(surfaceThermalEmissivity, 0.0, 1.0);
    const float surfaceReflectivity = 1.0 - clampedSurfaceEmissivity;
    const float lowerTransmittance = opticalProperties.lowerLayerLongwaveTransmittance;
    const float lowerEmissivity = opticalProperties.lowerLayerLongwaveEmissivity;
    const float upperEmissivity = opticalProperties.upperLayerLongwaveEmissivity;

    const float surfaceLowerCoupling = -clampedSurfaceEmissivity * lowerEmissivity;
    const float surfaceUpperCoupling = -clampedSurfaceEmissivity * lowerTransmittance * upperEmissivity;
    const float lowerUpperCoupling =
        -lowerEmissivity * upperEmissivity * (1.0 + surfaceReflectivity * lowerTransmittance);

    surfaceRowOut = float3(clampedSurfaceEmissivity, surfaceLowerCoupling, surfaceUpperCoupling);
    lowerRowOut = float3(
        surfaceLowerCoupling,
        lowerEmissivity * (2.0 - surfaceReflectivity * lowerEmissivity),
        lowerUpperCoupling
    );
    upperRowOut = float3(
        surfaceUpperCoupling,
        lowerUpperCoupling,
        upperEmissivity * (2.0 - lowerTransmittance * lowerTransmittance * surfaceReflectivity * upperEmissivity)
    );
}
