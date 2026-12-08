#pragma once

// Keep the four 16-byte rows in sync with @render/src/planet/type/PlanetAtmosphereDynamicsUniforms.hpp.
struct PlanetAtmosphereDynamicsUniforms {
    uint edgeCount;
    uint cellCount;
    float substepDeltaSeconds;
    float signedCoriolisAngularVelocityRadiansPerSecond;

    // x = surfaceMomentumDragCoefficient, y = orographicDragCoefficient,
    // z = orographicDragScaleHeightMeters, w = referenceSurfaceElevationMeters
    float4 dragAndOrographyParameters;

    // x = targetLowerLayerMassFraction, y = verticalMassExchangeTimescaleSeconds,
    // z = verticalMomentumMixingTimescaleSeconds, w = upperLayerRayleighDampingTimescaleSeconds
    float4 verticalExchangeParameters;

    // x = maximumEdgeOutflowDonorFraction, y = minimumRegularizationColumnMassKilogramsPerSquareMeter,
    // z = adiabaticIndexGamma, w = dynamicsStageModeFlag (0 = disabled, 1 = SSP-RK2 stage 1, 2 = SSP-RK2 stage 2)
    float4 numericalStabilityParameters;
};
