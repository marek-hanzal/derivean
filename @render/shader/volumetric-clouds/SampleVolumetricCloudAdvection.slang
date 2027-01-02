// Seamless world-space trilinear sampler for the 192x192x32 fp16 3D GPU advected cloud density & updraft volume
// with smooth radial fade across 8.5..12.0 km into the planetary procedural/orbital cloud field (zero boundary seam).
// References: Stam (1999); Schneider (2017, 2023 Nubis) (docs/credits.md).
#pragma once

#include "volumetric-clouds/VolumetricCloudAdvectionShared.slang"

struct AdvectedCloudFieldSample {
    float orographicAndImpulseDensity;
    float updraftAndCarveSignal;
    float domainWeight;
};

AdvectedCloudFieldSample sampleVolumetricCloudAdvectionAtWorldPosition(
    Sampler3D<half2> cloudAdvectionDensityVolume, VolumetricCloudAdvectionSamplingUniforms advectionUniforms,
    float3 worldPositionMeters, float sampleAltitudeMeters
) {
    AdvectedCloudFieldSample result;
    result.orographicAndImpulseDensity = 0.0;
    result.updraftAndCarveSignal = 0.0;
    result.domainWeight = 0.0;

    if (advectionUniforms.verticalMetricsAndActiveFlag.z <= 0.5 ||
        advectionUniforms.verticalMetricsAndActiveFlag.w <= 1.0e-4) {
        return result;
    }

    const float2 chartEastSouthMeters = float2(
        dot(worldPositionMeters, advectionUniforms.chartEastWorldAndPlanetRadius.xyz),
        dot(worldPositionMeters, advectionUniforms.chartSouthWorldAndElapsedSeconds.xyz)
    );
    const float2 horizontalCoordinate =
        (chartEastSouthMeters - advectionUniforms.originChartAltitudeAndInverseExtent.xy) *
        advectionUniforms.originChartAltitudeAndInverseExtent.w;
    const float verticalCoordinate =
        (sampleAltitudeMeters - advectionUniforms.originChartAltitudeAndInverseExtent.z) *
        advectionUniforms.verticalMetricsAndActiveFlag.x;

    if (horizontalCoordinate.x <= 0.0 || horizontalCoordinate.x >= 1.0 || horizontalCoordinate.y <= 0.0 ||
        horizontalCoordinate.y >= 1.0 || verticalCoordinate <= 0.0 || verticalCoordinate >= 1.0) {
        return result;
    }

    // Smooth radial fade across [8.5 km, 12.0 km] from the grid center eliminates any box seam against far clouds.
    const float2 centeredRadial = (horizontalCoordinate - float2(0.5, 0.5)) * 2.0;
    const float radialDistance = length(centeredRadial);
    const float horizontalFade = 1.0 - smoothstep(0.68, 0.98, radialDistance);
    const float verticalFade = smoothstep(0.0, 0.06, verticalCoordinate) * (1.0 - smoothstep(0.92, 1.0, verticalCoordinate));
    const float weight = horizontalFade * verticalFade * advectionUniforms.verticalMetricsAndActiveFlag.w;
    if (weight <= 1.0e-4) {
        return result;
    }

    const half2 sampled = cloudAdvectionDensityVolume.SampleLevel(
        float3(horizontalCoordinate.x, horizontalCoordinate.y, verticalCoordinate), 0.0
    );
    result.orographicAndImpulseDensity = saturate(float(sampled.x)) * weight;
    result.updraftAndCarveSignal = clamp(float(sampled.y), -1.0, 1.0) * weight;
    result.domainWeight = weight;
    return result;
}
