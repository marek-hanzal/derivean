// Neutral Band B relief pass-through preserving 100% optical parity across the Band A (Sparse SDF) <-> Band B
// (GPU Terrain Meshlets) handoff with zero grazing POM steps, zero double normal perturbation, and zero darkening.
#pragma once

struct BandBReliefParallaxResult {
    float3 displacedChartPointMeters;
    float3 perturbedWorldNormalUnit;
    float cavityAmbientOcclusion;
    float directSelfShadowVisibility;
    float activeWeight;
};

BandBReliefParallaxResult evaluateBandBSteepWallReliefParallax(
    float3 chartPointMeters, float3 worldNormalUnit, float3 radialUpUnit, float3 chartEastWorldUnit,
    float3 chartUpWorldUnit, float3 chartSouthWorldUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, float isotropicFootprintMeters, float stratigraphicHeightOffsetMeters,
    float3 stratigraphicGradientChart, float bedrockAndTalusWeight
) {
    BandBReliefParallaxResult result;
    result.displacedChartPointMeters = chartPointMeters;
    result.perturbedWorldNormalUnit = worldNormalUnit;
    result.cavityAmbientOcclusion = 1.0;
    result.directSelfShadowVisibility = 1.0;
    result.activeWeight = 0.0;
    return result;
}
