#pragma once

// Matches RadiativeJumpUniforms.hpp. Only the planet jump reads the differentiation tail.
struct RadiativeJumpUniforms {
    uint elementCount;
    float jumpDeltaSeconds;
    float spaceBackgroundTemperatureKelvin;
    float thermalMixedLayerReferenceDepthMeters;
    float4 sunDirectionAndSolarConstant;
    float4 solarArcPhaseParameters;
    float4 solarArcGeometryParameters;
    float4 surfaceAnchorDirection;
    float4 interiorReservoirParameters;
    float4 interiorCrustParameters;
    float4 interiorConvectionParameters;
    float4 surfaceInteriorAnchorState;
    float4 interiorPlumeParameters;
    float4 interiorTwoLayerParameters;
    float4 interiorRayleighBenardParameters;
    float4 interiorInverseHeatCapacitySplit;
    float4 interiorRayleighPhysicsParameters;
    float4 interiorDifferentiationDensityParameters;
    float4 interiorDifferentiationRateParameters;
    float4 interiorIsostasyParameters;
    float4 interiorIsostasyBoundsParameters;
#if defined(DERIVEAN_PLANET_RADIATIVE_JUMP)
    uint crustAgeWholeSecondsHigh;
    uint crustAgeWholeSecondsLow;
    uint crustAgeFractionalSeconds;
    float initialMantleSourceMassLow;
#endif
};
