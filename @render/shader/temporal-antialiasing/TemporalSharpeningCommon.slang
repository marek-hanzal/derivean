// Robust Contrast-Adaptive Sharpening (AMD FidelityFX RCAS, 2021; see docs/credits.md) evaluated strictly AFTER
// temporal history storage and strictly BEFORE AgX display tone mapping (zero feedback-loop ringing).
// Operates in hue-preserving peak-channel tone-compressed HDR space ([0, 1) per RGB channel) so sunlit warm rock,
// incandescent details, and bright sky stay crisp without channel clipping or silhouette halos.
#pragma once

#include "temporal-antialiasing/TemporalAntialiasingCommon.slang"

static const float contrastAdaptiveSharpeningMaximumLobe = -0.1875;

// Hue-preserving peak-channel tone compression strictly bounds every RGB component inside [0, 1).
float3 compressLinearRadiancePeakChannel(float3 linearRadiance) {
    const float3 sanitized = sanitizeTemporalLinearRadiance(linearRadiance);
    const float peakChannel = max(sanitized.r, max(sanitized.g, sanitized.b));
    return sanitized / (1.0 + peakChannel);
}

float3 expandLinearRadiancePeakChannel(float3 compressedRadiance) {
    const float3 clamped = clamp(compressedRadiance, float3(0.0, 0.0, 0.0), float3(0.9999, 0.9999, 0.9999));
    const float peakChannel = max(clamped.r, max(clamped.g, clamped.b));
    return sanitizeTemporalLinearRadiance(clamped / max(1.0 - peakChannel, 1.0e-4));
}

float3 applyContrastAdaptiveSharpeningLinearRadiance(Sampler2D sceneLinearTexture, float2 textureCoordinate,
                                                     float2 inverseSceneDimensions,
                                                     float4 activeViewportCoordinateBounds, float sharpeningStrength) {
    const float2 minimumCoordinate = activeViewportCoordinateBounds.xy;
    const float2 maximumCoordinate = activeViewportCoordinateBounds.zw;
    const float2 clampedCenterCoordinate = clamp(textureCoordinate, minimumCoordinate, maximumCoordinate);
    const float3 centerLinear =
        sanitizeTemporalLinearRadiance(sceneLinearTexture.SampleLevel(clampedCenterCoordinate, 0.0).rgb);
    if (sharpeningStrength <= 1.0e-4) {
        return centerLinear;
    }

    const float2 northCoordinate =
        clamp(clampedCenterCoordinate + float2(0.0, -inverseSceneDimensions.y), minimumCoordinate, maximumCoordinate);
    const float2 southCoordinate =
        clamp(clampedCenterCoordinate + float2(0.0, inverseSceneDimensions.y), minimumCoordinate, maximumCoordinate);
    const float2 westCoordinate =
        clamp(clampedCenterCoordinate + float2(-inverseSceneDimensions.x, 0.0), minimumCoordinate, maximumCoordinate);
    const float2 eastCoordinate =
        clamp(clampedCenterCoordinate + float2(inverseSceneDimensions.x, 0.0), minimumCoordinate, maximumCoordinate);

    const float3 northLinear = sanitizeTemporalLinearRadiance(sceneLinearTexture.SampleLevel(northCoordinate, 0.0).rgb);
    const float3 southLinear = sanitizeTemporalLinearRadiance(sceneLinearTexture.SampleLevel(southCoordinate, 0.0).rgb);
    const float3 westLinear = sanitizeTemporalLinearRadiance(sceneLinearTexture.SampleLevel(westCoordinate, 0.0).rgb);
    const float3 eastLinear = sanitizeTemporalLinearRadiance(sceneLinearTexture.SampleLevel(eastCoordinate, 0.0).rgb);

    const float3 centerTone = compressLinearRadiancePeakChannel(centerLinear);
    const float3 northTone = compressLinearRadiancePeakChannel(northLinear);
    const float3 southTone = compressLinearRadiancePeakChannel(southLinear);
    const float3 westTone = compressLinearRadiancePeakChannel(westLinear);
    const float3 eastTone = compressLinearRadiancePeakChannel(eastLinear);

    const float3 neighborMinimum = min(min(northTone, westTone), min(eastTone, southTone));
    const float3 neighborMaximum = max(max(northTone, westTone), max(eastTone, southTone));
    const float3 crossMinimum = min(neighborMinimum, centerTone);
    const float3 crossMaximum = max(neighborMaximum, centerTone);

    const float3 hitMinimum = crossMinimum / max(4.0 * neighborMaximum, float3(1.0e-5, 1.0e-5, 1.0e-5));
    const float3 hitMaximum =
        (float3(1.0, 1.0, 1.0) - crossMaximum) / min(4.0 * neighborMinimum - 4.0, float3(-1.0e-5, -1.0e-5, -1.0e-5));
    const float3 lobePerChannel = max(-hitMinimum, hitMaximum);
    const float conservativeLobe = max(lobePerChannel.r, max(lobePerChannel.g, lobePerChannel.b));
    const float filterWeight =
        clamp(conservativeLobe, contrastAdaptiveSharpeningMaximumLobe, 0.0) * saturate(sharpeningStrength);
    if (filterWeight >= -1.0e-5) {
        return centerLinear;
    }

    const float normalizationDenominator = max(1.0 + 4.0 * filterWeight, 0.25);
    const float3 sharpenedTone =
        (filterWeight * (northTone + westTone + eastTone + southTone) + centerTone) / normalizationDenominator;
    return expandLinearRadiancePeakChannel(sharpenedTone);
}
