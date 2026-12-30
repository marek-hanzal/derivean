#pragma once

// Shared linear-HDR optical bloom structures and soft-knee/Karis helpers
// following Jimenez (2014) Next Generation Post Processing in Call of Duty: Advanced Warfare
// and Karis (2013) Real Shading in Unreal Engine 4 (see docs/credits.md).

struct HdrBloomVertexOutput {
    float4 clipPosition : SV_Position;
    float2 textureCoordinate : TEXCOORD0;
};

struct HdrBloomDownsampleUniforms {
    // xy: 1.0 / destinationDimensions, z: applyPrefilterAndKaris (>0.5), w: maximumHalfFloatRadiance.
    float4 inverseDestinationAndFlags;
    // x: threshold, y: threshold - softKnee, z: 2.0 * softKnee, w: 0.25 / softKnee.
    float4 thresholdAndKnee;
    // x: destinationWidthPixels, y: destinationHeightPixels, zw: reserved.
    uint4 destinationDimensions;
};

struct HdrBloomUpsampleUniforms {
    // xy: 1.0 / destinationDimensions, z: upsampleScatterWeight, w: reserved.
    float4 inverseDestinationAndScatterWeight;
    // x: destinationWidthPixels, y: destinationHeightPixels, zw: reserved.
    uint4 destinationDimensions;
};

struct HdrBloomCompositeUniforms {
    // x: bloomIntensity, y: exposureScale, z: contrastAdaptiveSharpeningStrength (0 disables RCAS), w: reserved.
    float4 bloomParameters;
    // xy: inverse scene texture dimensions (1/width, 1/height) for RCAS neighbor taps, zw: reserved.
    float4 inverseSceneDimensionsAndReserved;
    // xy: minimum active viewport texel-center UV, zw: maximum active viewport texel-center UV.
    float4 activeViewportCoordinateBounds;
};

// Strictly below R11G11B10_UFLOAT's B10_UFLOAT finite maximum (64,512.0) to prevent +Inf/NaN overflow.
static const float hdrBloomMaximumSafeFloat10Radiance = 64000.0;
// Pass-0 prefilter and additive upsample cap (16,000 * 3.68928 = 59,028.48 < 64,512.0 B10_UFLOAT max).
static const float hdrBloomMaximumMipContributionRadiance = 16000.0;

float3 sanitizeHdrBloomRadiance(float3 radiance, float maximumValue) {
    const float3 finiteRadiance = select(isfinite(radiance), radiance, float3(0.0, 0.0, 0.0));
    return clamp(finiteRadiance, float3(0.0, 0.0, 0.0), float3(maximumValue, maximumValue, maximumValue));
}

// Quadratic C1 soft-knee threshold: returns exact 0.0 for all matte rock below (threshold - softKnee)
// and smoothly extracts excess linear radiance for incandescent sources and solar optics.
float3 applyPhysicalBloomSoftKnee(float3 linearRadiance, float4 thresholdAndKnee) {
    const float peakChannel = max(linearRadiance.r, max(linearRadiance.g, linearRadiance.b));
    if (peakChannel <= 1.0e-6) {
        return float3(0.0, 0.0, 0.0);
    }
    const float softRamp = clamp(peakChannel - thresholdAndKnee.y, 0.0, thresholdAndKnee.z);
    const float softContribution = softRamp * softRamp * thresholdAndKnee.w;
    const float extracted = max(softContribution, peakChannel - thresholdAndKnee.x);
    return linearRadiance * (max(extracted, 0.0) / peakChannel);
}

float evaluateBloomKarisWeight(float3 color) {
    const float luminance = dot(color, float3(0.2126, 0.7152, 0.0722));
    // Gentle Karis compression suppresses extreme specular fireflies (>50x) while preserving genuine fiery
    // incandescent lava rift and upwelling-pool energy into the 6-mip bloom pyramid.
    return 1.0 / (1.0 + 0.18 * max(luminance, 0.0));
}
