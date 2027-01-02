#pragma once

// Shared filmic post-processing structures and helpers:
// - 256-bin GPU luminance histogram and asymmetric eye adaptation (Lagarde & de Rousiers 2014)
// - Energy-conserving Dual-Kawase bloom with Karis firefly suppression (Jiménez 2014; Karis 2013)
// - Wide-angle physical veiling glare (Spencer et al. 1995; CIE 146:2002)
// - 32x32x32 log-inset AgX display lookup transform (Troy Sobotka 2022-2024)
// See docs/credits.md for full primary citations.

struct FullscreenTriangleVertexOutput {
    float4 clipPosition : SV_Position;
    float2 textureCoordinate : TEXCOORD0;
};

struct LuminanceHistogramBuildUniforms {
    // xy: active viewport origin [px], zw: active viewport extent [px].
    uint4 viewportOriginAndExtent;
    // x: minimumLog2Luminance, y: inverseLog2LuminanceSpan, z: inverseSceneWidth, w: inverseSceneHeight.
    float4 logLuminanceRangeAndInverseDimensions;
    // x: sampleStridePixels (1 or 2), y: sceneWidthPixels, z: sceneHeightPixels, w: reserved.
    uint4 samplingDimensionsAndStride;
};

struct EyeAdaptationResolveUniforms {
    // x: minimumLog2Luminance, y: log2LuminanceSpan, z: lowHistogramPercentile, w: highHistogramPercentile.
    float4 logLuminanceAndPercentiles;
    // x: frameDeltaSeconds, y: darkToLightTimeConstantSeconds, z: lightToDarkTimeConstantSeconds, w: targetKeyLuminance.
    float4 adaptationTimingAndKey;
    // x: minimumExposureScale, y: maximumExposureScale, z: manualExposureScale, w: packedFlags.
    float4 exposureLimitsAndFlags;
};

// Persistent 16-byte GPU eye-adaptation state (1 element in RWStructuredBuffer).
struct EyeAdaptationStateRecord {
    float adaptedExposureScale;
    float targetExposureScale;
    float filteredMeanLuminance;
    float initializedFlag;
};

struct DualKawaseDownsampleUniforms {
    // xy: 1.0 / destinationDimensions, z: applyPrefilterAndKaris (>0.5), w: maximumSafeRadiance.
    float4 inverseDestinationAndFlags;
    // x: threshold, y: threshold - softKnee, z: 2.0 * softKnee, w: 0.25 / softKnee.
    float4 thresholdAndKnee;
    // x: destinationWidthPixels, y: destinationHeightPixels, z: autoExposureFlag (1 = enabled), w: reserved.
    uint4 destinationDimensionsAndFlags;
    // x: manualExposureScale, yzw: reserved.
    float4 exposureParameters;
};

struct DualKawaseUpsampleUniforms {
    // xy: 1.0 / destinationDimensions, z: upsampleScatterWeight, w: filterRadiusTexels.
    float4 inverseDestinationAndScatterWeight;
    // x: destinationWidthPixels, y: destinationHeightPixels, zw: reserved.
    uint4 destinationDimensions;
};

struct FilmicDisplayLookupBakeUniforms {
    // x: agxLookPreset (0 = Punchy, 1 = Neutral), y: lookupDimension (32), zw: reserved.
    uint4 lookupParameters;
};

struct FilmicCompositeUniforms {
    // x: bloomIntensity, y: veilingGlareIntensity, z: manualExposureScale, w: bloomPyramidNormalizationGain.
    float4 bloomAndGlareParameters;
    // x: threshold, y: threshold - softKnee, z: 2.0 * softKnee, w: 0.25 / softKnee.
    float4 thresholdAndKnee;
    // x: veilingGlareNormalizationGain, y: lookupDimension, z: autoExposureEnabled (>0.5), w: reserved.
    float4 normalizationAndFlags;
    // xy: minimum active viewport texel-center coordinate, zw: maximum active viewport texel-center coordinate.
    float4 activeViewportCoordinateBounds;
};

static const float filmicMaximumSafeHalfFloatRadiance = 64000.0;
static const float filmicMaximumBloomMipRadiance = 16000.0;
static const uint filmicHistogramBinCount = 256u;

float3 sanitizeFilmicRadiance(float3 radiance, float maximumValue) {
    const float3 finiteRadiance = select(isfinite(radiance), radiance, float3(0.0, 0.0, 0.0));
    return clamp(finiteRadiance, float3(0.0, 0.0, 0.0), float3(maximumValue, maximumValue, maximumValue));
}

float evaluateRec709Luminance(float3 linearRadiance) {
    return dot(linearRadiance, float3(0.2126, 0.7152, 0.0722));
}

// Quadratic C1 soft-knee threshold: returns exact 0.0 for all matte rock below (threshold - softKnee)
// and smoothly extracts excess linear radiance for incandescent sources, specular water glints, and solar optics.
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

// Partial Karis luminance-weighted average weight suppressing extreme sub-pixel specular and molten fireflies
// while preserving genuine incandescent rift and solar highlight energy.
float evaluateBloomKarisWeight(float3 linearColor) {
    const float luminance = evaluateRec709Luminance(linearColor);
    return 1.0 / (1.0 + 0.18 * max(luminance, 0.0));
}

uint mapLinearLuminanceToHistogramBin(float linearLuminance, float minimumLog2Luminance,
                                      float inverseLog2LuminanceSpan) {
    if (linearLuminance <= 1.0e-6) {
        return 0u;
    }
    const float normalizedLogLuminance =
        saturate((log2(linearLuminance) - minimumLog2Luminance) * inverseLog2LuminanceSpan);
    return min(uint(round(normalizedLogLuminance * float(filmicHistogramBinCount - 1u))),
               filmicHistogramBinCount - 1u);
}
