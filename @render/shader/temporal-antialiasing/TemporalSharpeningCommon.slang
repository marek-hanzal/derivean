// Robust Contrast-Adaptive Sharpening (AMD FidelityFX RCAS, 2021; see docs/credits.md) evaluated strictly AFTER
// temporal history storage and strictly BEFORE AgX display tone mapping (zero feedback-loop ringing).
// Operates in Karis perceptual tone-compressed HDR space so rock facets and cooling columns stay crisp without
// high-contrast silhouette halos or HDR highlight ringing.
#pragma once

#include "temporal-antialiasing/TemporalAntialiasingCommon.slang"

static const float contrastAdaptiveSharpeningMaximumLobe = -0.1875;

float3 applyContrastAdaptiveSharpeningLinearRadiance(Sampler2D sceneLinearTexture, float2 textureCoordinate,
                                                     float2 inverseSceneDimensions, float sharpeningStrength) {
    const float3 centerLinear = sanitizeTemporalLinearRadiance(sceneLinearTexture.SampleLevel(textureCoordinate, 0.0).rgb);
    if (sharpeningStrength <= 1.0e-4) {
        return centerLinear;
    }

    const float3 northLinear = sanitizeTemporalLinearRadiance(
        sceneLinearTexture.SampleLevel(textureCoordinate + float2(0.0, -inverseSceneDimensions.y), 0.0).rgb);
    const float3 southLinear = sanitizeTemporalLinearRadiance(
        sceneLinearTexture.SampleLevel(textureCoordinate + float2(0.0, inverseSceneDimensions.y), 0.0).rgb);
    const float3 westLinear = sanitizeTemporalLinearRadiance(
        sceneLinearTexture.SampleLevel(textureCoordinate + float2(-inverseSceneDimensions.x, 0.0), 0.0).rgb);
    const float3 eastLinear = sanitizeTemporalLinearRadiance(
        sceneLinearTexture.SampleLevel(textureCoordinate + float2(inverseSceneDimensions.x, 0.0), 0.0).rgb);

    const float3 centerTone = compressLinearRadianceKaris(centerLinear);
    const float3 northTone = compressLinearRadianceKaris(northLinear);
    const float3 southTone = compressLinearRadianceKaris(southLinear);
    const float3 westTone = compressLinearRadianceKaris(westLinear);
    const float3 eastTone = compressLinearRadianceKaris(eastLinear);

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

    const float normalizationDenominator = max(1.0 + 4.0 * filterWeight, 0.25);
    const float3 sharpenedTone =
        (filterWeight * (northTone + westTone + eastTone + southTone) + centerTone) / normalizationDenominator;
    return expandLinearRadianceKaris(sharpenedTone);
}
