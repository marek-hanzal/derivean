// Shared uniform layouts and lookup sampling helpers for GPU aerial perspective froxel volumes (64x36x32)
// and cached 2D direct atmospheric Beer-Lambert transmittance lookup textures (256x64).
// References: Bruneton & Neyret (2008); Hillaire (2020) (docs/credits.md).
#pragma once

#include "world/AtmosphericOpticalUniforms.slang"
#include "world/AtmosphericScatteringCommon.slang"

static const float aerialFroxelWidthTexels = 64.0;
static const float aerialFroxelHeightTexels = 36.0;
static const float aerialFroxelDepthSlices = 32.0;
static const float aerialFroxelMaximumXIndex = 63.0;
static const float aerialFroxelMaximumYIndex = 35.0;
static const float aerialFroxelMaximumSliceIndex = 31.0;
static const float aerialFroxelInverseMaximumSliceSquared = 1.0 / (31.0 * 31.0);
static const float aerialFroxelInverseDepth = 1.0 / 32.0;

static const float directTransmittanceWidthTexels = 256.0;
static const float directTransmittanceHeightTexels = 64.0;
static const float directTransmittanceMaximumXIndex = 255.0;
static const float directTransmittanceMaximumYIndex = 63.0;

// Exact 48-byte mirror of AtmosphereLookupSamplingUniforms in AtmosphereLookupUniforms.hpp.
struct AtmosphereLookupSamplingUniforms {
    // xy: viewport origin in render-target pixels, zw: inverse viewport extent (1 / width, 1 / height).
    float4 viewportOriginAndInverseSize;
    // x: maximum aerial froxel distance (m), y: inverse maximum distance (1 / m),
    // z: froxel lookup active (> 0.5), w: direct transmittance lookup active (> 0.5).
    float4 aerialRangeAndLookupFlags;
    // xyz: precomputed normalized twilight afterglow chromaticity RGB, w: reserved padding.
    float4 normalizedAfterglowAndReserved;
};

// Exact 336-byte mirror of AerialPerspectiveFroxelBakeUniforms in AtmosphereLookupUniforms.hpp.
struct AerialPerspectiveFroxelBakeUniforms {
    float4 localCameraLookAndMaximumDistance;
    float4 localCameraRightAndSolarLuminosity;
    float4 localCameraUpAndActiveFlag;
    float4 localObserverAndSolarRadiusRadians;
    float4 localSunDirectionAndScaleHeightMeters;
    // x: planet radius (m), y: atmospheric pressure scale, z: lunar eclipse umbra depth, w: reserved.
    float4 planetRadiusAndPressureParameters;
    // xyz: local Moon direction in chart space, w: dark-adapted lunar irradiance scale.
    float4 localMoonDirectionAndIrradianceScale;
    float4 chartEastWorldAndReserved;
    float4 chartUpWorldAndReserved;
    float4 chartSouthWorldAndReserved;
    AtmosphericOpticalUniforms atmosphericOptics;
};

// Exact 192-byte mirror of AtmosphereTransmittanceBakeUniforms in AtmosphereLookupUniforms.hpp.
struct AtmosphereTransmittanceBakeUniforms {
    // x: planet radius (m), y: atmospheric density scale height (m), z: pressure scale, w: bake active (> 0.5).
    float4 planetRadiusScaleHeightAndPressure;
    AtmosphericOpticalUniforms atmosphericOptics;
};

// Samples the 64x36x32 quadratic-depth aerial perspective froxel volume using exact distance-linear slice
// interpolation (eliminating square-root over-estimation in the near field [0, d(1)]) and exponential Beer-Lambert
// optical depth reconstruction across all three Rec.709 RGB spectral channels.
void sampleAerialPerspectiveFroxelVolume(
    Sampler3D inscatterVolume, Sampler3D opticalDepthVolume, AtmosphereLookupSamplingUniforms lookupUniforms,
    float2 clipPositionPixels, float viewDistanceMeters, out float3 airTransmittanceOut, out float3 airInscatterOut
) {
    const float2 screenCoordinate = saturate(
        (clipPositionPixels - lookupUniforms.viewportOriginAndInverseSize.xy) *
        lookupUniforms.viewportOriginAndInverseSize.zw
    );
    const float2 froxelHorizontalCoordinate = float2(
        (screenCoordinate.x * aerialFroxelMaximumXIndex + 0.5) * (1.0 / aerialFroxelWidthTexels),
        (screenCoordinate.y * aerialFroxelMaximumYIndex + 0.5) * (1.0 / aerialFroxelHeightTexels)
    );

    const float normalizedDistance = saturate(viewDistanceMeters * lookupUniforms.aerialRangeAndLookupFlags.y);
    const float slicePosition = sqrt(normalizedDistance) * aerialFroxelMaximumSliceIndex;
    const float lowerSliceIndex = min(floor(slicePosition), aerialFroxelMaximumSliceIndex - 1.0);
    const float upperSliceIndex = lowerSliceIndex + 1.0;
    const float lowerDistanceFraction =
        (lowerSliceIndex * lowerSliceIndex) * aerialFroxelInverseMaximumSliceSquared;
    const float upperDistanceFraction =
        (upperSliceIndex * upperSliceIndex) * aerialFroxelInverseMaximumSliceSquared;
    const float distanceLinearFraction = saturate(
        (normalizedDistance - lowerDistanceFraction) /
        max(upperDistanceFraction - lowerDistanceFraction, 1.0e-7)
    );
    const float froxelDepthCoordinate = (lowerSliceIndex + distanceLinearFraction + 0.5) * aerialFroxelInverseDepth;

    const float3 sampleCoordinate = float3(froxelHorizontalCoordinate, froxelDepthCoordinate);
    airInscatterOut = max(inscatterVolume.SampleLevel(sampleCoordinate, 0.0).rgb, float3(0.0, 0.0, 0.0));
    const float3 spectralOpticalDepth =
        max(opticalDepthVolume.SampleLevel(sampleCoordinate, 0.0).rgb, float3(0.0, 0.0, 0.0));
    airTransmittanceOut = exp(-spectralOpticalDepth);
}

// Samples the cached 256x64 2D direct Beer-Lambert transmittance lookup texture parameterized by
// (sqrt(horizon-clamped zenith cosine fraction), sqrt(altitude fraction)).
float3 sampleAtmosphereDirectTransmittanceLookup(
    Sampler2D directTransmittanceTexture, float surfaceAltitudeMeters, float lightZenithCosine,
    float planetRadiusMeters, float densityScaleHeightMeters
) {
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float topHeightMeters = atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float clampedAltitudeMeters = clamp(surfaceAltitudeMeters, 0.0, topHeightMeters);
    const float radiusRatio = planetRadiusMeters / max(planetRadiusMeters + clampedAltitudeMeters, 1.0);
    const float horizonCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));
    const float zenithFraction = saturate(
        (clamp(lightZenithCosine, horizonCosine, 1.0) - horizonCosine) / max(1.0 - horizonCosine, 1.0e-5)
    );
    const float horizontalCoordinate =
        (sqrt(zenithFraction) * directTransmittanceMaximumXIndex + 0.5) * (1.0 / directTransmittanceWidthTexels);
    const float verticalCoordinate =
        (sqrt(clampedAltitudeMeters / topHeightMeters) * directTransmittanceMaximumYIndex + 0.5) *
        (1.0 / directTransmittanceHeightTexels);
    return saturate(directTransmittanceTexture.SampleLevel(float2(horizontalCoordinate, verticalCoordinate), 0.0).rgb);
}
