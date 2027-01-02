// World-space sampler for the 64x64 Terrain-to-Cloud Bounce Radiance Map with smooth outer fallback blending
// and altitude/height-fraction attenuation coupling upward surface radiance into cloud undersides & valley mist.
// References: Warren (2019); Hudson & Warren (2007); Key et al. (2001); Malinka et al. (2016) (docs/credits.md).
#pragma once

#include "terrain-bounce/TerrainBounceShared.slang"
#include "world/CloudMacroFieldCommon.slang"

float3 sampleTerrainBounceRadianceAtWorldPosition(
    Sampler2D<half4> terrainBounceRadianceTexture, TerrainBounceSamplingUniforms bounceUniforms,
    float3 worldPositionMeters, out float surfaceAlbedoLuminanceOut
) {
    surfaceAlbedoLuminanceOut = 0.16;
    if (bounceUniforms.originChartAndInverseExtentMeters.w <= 0.5) {
        return bounceUniforms.fallbackBounceRadianceAndCloudBaseMeters.xyz;
    }
    const float2 chartEastSouthMeters = float2(
        dot(worldPositionMeters, bounceUniforms.chartEastWorldAndBounceScale.xyz),
        dot(worldPositionMeters, bounceUniforms.chartSouthWorldAndCloudAlbedo.xyz)
    );
    const float2 normalizedCoordinate =
        (chartEastSouthMeters - bounceUniforms.originChartAndInverseExtentMeters.xy) *
        bounceUniforms.originChartAndInverseExtentMeters.z;
    const float2 edgeDistance = min(normalizedCoordinate, float2(1.0, 1.0) - normalizedCoordinate);
    const float insideMapWeight = smoothstep(0.0, 0.08, min(edgeDistance.x, edgeDistance.y));
    const float3 fallbackRadiance = bounceUniforms.fallbackBounceRadianceAndCloudBaseMeters.xyz;
    if (insideMapWeight <= 1.0e-4) {
        return fallbackRadiance;
    }
    const half4 sampledBounce = terrainBounceRadianceTexture.SampleLevel(saturate(normalizedCoordinate), 0.0);
    surfaceAlbedoLuminanceOut = lerp(0.16, float(sampledBounce.a), insideMapWeight);
    return lerp(fallbackRadiance, max(float3(sampledBounce.rgb), float3(0.0, 0.0, 0.0)), insideMapWeight);
}

// Evaluates physically attenuated upward terrain bounce scattering entering a volumetric cloud sample from below.
// Strongly illuminates cloud undersides (heightFraction -> 0) and decays smoothly into cloud interiors/tops so
// sunlit crowns remain crisp white while cloud bases reflect snow Ice Blink, golden desert, dark ocean, or red lava.
float3 evaluateTerrainToCloudBounceScattering(
    Sampler2D<half4> terrainBounceRadianceTexture, TerrainBounceSamplingUniforms bounceUniforms,
    float3 worldPositionMeters, float heightFraction, float localCloudOpticalDepthFromBase, float cloudCoverage
) {
    if (bounceUniforms.originChartAndInverseExtentMeters.w <= 0.5 ||
        bounceUniforms.chartEastWorldAndBounceScale.w <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }
    float surfaceAlbedoLuminance = 0.16;
    const float3 upwardSurfaceRadianceRgb = sampleTerrainBounceRadianceAtWorldPosition(
        terrainBounceRadianceTexture, bounceUniforms, worldPositionMeters, surfaceAlbedoLuminance
    );
    return evaluateTerrainBounceUndersideAttenuation(
        upwardSurfaceRadianceRgb, heightFraction, localCloudOpticalDepthFromBase, cloudCoverage,
        bounceUniforms.chartEastWorldAndBounceScale.w
    );
}
