// Shared Temporal Super-Resolution (TSR) uniform layouts, YCoCg color-space transforms,
// Karis (2014) luminance tone-weighting, 5-tap Catmull-Rom bicubic history filtering,
// Salvi (2016) YCoCg variance clipping, and HDR-safe AMD FidelityFX RCAS sharpening.
// References: Halton (1960); Malvar & Sullivan (2003); Karis (2014); Salvi (2016);
// Jimenez et al. (2016); AMD FidelityFX Super Resolution 1.0 RCAS (2021) (docs/credits.md).
#pragma once

static const float temporalSuperResolutionMaximumLinearRadiance = 64000.0;
static const float temporalSuperResolutionSkyEncodedDepth = 65000.0;
static const float temporalSuperResolutionSharpeningLimit = 0.1875;

// Matches C++ TemporalMotionVectorUniforms (224 bytes, std140).
struct TemporalMotionVectorUniforms {
    float4x4 previousUnjitteredViewProjection;
    float4 cameraDisplacementProjectedMetersAndHistoryFlag;
    float4 unjitteredViewLookAndNearPlaneMeters;
    float4 viewRightScaledAndFarPlaneMeters;
    float4 viewUpScaledAndReserved;
    float4 previousCameraLookUnitAndReserved;
    float4 jitterNormalizedDeviceAndViewportCoordinates;
    float4 inverseInternalAndBackingSizes;
    float4 previousInternalOriginAndExtentCoordinates;
    uint4 internalViewportOriginAndExtent;
    uint4 backingDimensionsAndPreviousInternalExtent;
};

// Matches C++ TemporalResolveUniforms (96 bytes, std140).
struct TemporalResolveUniforms {
    uint4 displayViewportOriginAndExtent;
    uint4 internalViewportOriginAndExtent;
    uint4 backingDimensionsAndFlags;
    float4 jitterPixelsAndRenderScale;
    float4 inverseDisplayAndBackingSizes;
    float4 displayBoundsCenterCoordinates;
};

// Matches C++ TemporalSharpeningUniforms (48 bytes, std140).
struct TemporalSharpeningUniforms {
    uint4 displayViewportOriginAndExtent;
    uint4 backingDimensionsAndFlags;
    float4 sharpeningParameters;
};

float3 sanitizeTemporalLinearRadiance(float3 linearRadianceRgb) {
    const float3 finiteRadiance = float3(
        isfinite(linearRadianceRgb.x) ? linearRadianceRgb.x : 0.0,
        isfinite(linearRadianceRgb.y) ? linearRadianceRgb.y : 0.0,
        isfinite(linearRadianceRgb.z) ? linearRadianceRgb.z : 0.0
    );
    return clamp(finiteRadiance, float3(0.0, 0.0, 0.0),
                 float3(temporalSuperResolutionMaximumLinearRadiance,
                        temporalSuperResolutionMaximumLinearRadiance,
                        temporalSuperResolutionMaximumLinearRadiance));
}

float computeTemporalLuminance(float3 linearRadianceRgb) {
    return max(dot(linearRadianceRgb, float3(0.2126, 0.7152, 0.0722)), 0.0);
}

// Karis (2014) reversible luminance compression prevents bright molten/solar specular fireflies from
// dominating neighborhood averages or causing temporal shimmer in linear HDR accumulation.
float3 applyKarisLuminanceCompression(float3 linearRadianceRgb) {
    const float3 safeRadiance = sanitizeTemporalLinearRadiance(linearRadianceRgb);
    const float luminance = computeTemporalLuminance(safeRadiance);
    return safeRadiance / (1.0 + luminance);
}

float3 invertKarisLuminanceCompression(float3 compressedRadianceRgb) {
    const float3 clampedCompressed = max(compressedRadianceRgb, float3(0.0, 0.0, 0.0));
    const float compressedLuminance = computeTemporalLuminance(clampedCompressed);
    const float inverseDenominator = 1.0 / max(1.0 - compressedLuminance, 1.5e-5);
    return sanitizeTemporalLinearRadiance(clampedCompressed * inverseDenominator);
}

// Malvar & Sullivan (2003) YCoCg transform decorrelates luminance from chrominance for tighter clipping.
float3 convertLinearRgbToYCoCg(float3 linearRgb) {
    const float orangeChroma = linearRgb.r - linearRgb.b;
    const float intermediate = linearRgb.b + 0.5 * orangeChroma;
    const float greenChroma = linearRgb.g - intermediate;
    const float luminance = intermediate + 0.5 * greenChroma;
    return float3(luminance, orangeChroma, greenChroma);
}

float3 convertYCoCgToLinearRgb(float3 colorYCoCg) {
    const float intermediate = colorYCoCg.x - 0.5 * colorYCoCg.z;
    const float green = colorYCoCg.z + intermediate;
    const float blue = intermediate - 0.5 * colorYCoCg.y;
    const float red = blue + colorYCoCg.y;
    return max(float3(red, green, blue), float3(0.0, 0.0, 0.0));
}

// Karis (2014) ray-AABB intersection in YCoCg space avoids per-channel clamping hue shifts on edges.
float3 clipHistoryToNeighborhoodBoxYCoCg(float3 historyYCoCg, float3 boxMinimumYCoCg, float3 boxMaximumYCoCg) {
    const float3 boxCenter = 0.5 * (boxMaximumYCoCg + boxMinimumYCoCg);
    const float3 boxHalfExtent = max(0.5 * (boxMaximumYCoCg - boxMinimumYCoCg), float3(1.0e-5, 1.0e-5, 1.0e-5));
    const float3 offsetFromCenter = historyYCoCg - boxCenter;
    const float3 unitOffset = abs(offsetFromCenter / boxHalfExtent);
    const float maximumUnitAxis = max(unitOffset.x, max(unitOffset.y, unitOffset.z));
    if (maximumUnitAxis > 1.0) {
        return boxCenter + offsetFromCenter / maximumUnitAxis;
    }
    return clamp(historyYCoCg, boxMinimumYCoCg, boxMaximumYCoCg);
}

// 5-tap Catmull-Rom bicubic history resampling (Jimenez et al. 2016) clamped to active viewport texels.
float4 sampleCatmullRomFiveTap(Sampler2D historyTexture, float2 sampleTextureCoordinate, float2 backingTextureSize,
                               float2 inverseBackingTextureSize, float2 minimumCenterCoordinate,
                               float2 maximumCenterCoordinate) {
    const float2 texelPosition = sampleTextureCoordinate * backingTextureSize;
    const float2 centerTexel = floor(texelPosition - float2(0.5, 0.5)) + float2(0.5, 0.5);
    const float2 fraction = texelPosition - centerTexel;
    const float2 fractionSquared = fraction * fraction;

    const float2 weightZero = fraction * (-0.5 + fraction * (1.0 - 0.5 * fraction));
    const float2 weightOne = float2(1.0, 1.0) + fractionSquared * (-2.5 + 1.5 * fraction);
    const float2 weightTwo = fraction * (0.5 + fraction * (2.0 - 1.5 * fraction));
    const float2 weightThree = fractionSquared * (-0.5 + 0.5 * fraction);

    const float2 combinedWeightOneTwo = weightOne + weightTwo;
    const float2 offsetOneTwo = weightTwo / max(combinedWeightOneTwo, float2(1.0e-5, 1.0e-5));

    const float2 coordinateZero =
        clamp((centerTexel - float2(1.0, 1.0)) * inverseBackingTextureSize, minimumCenterCoordinate, maximumCenterCoordinate);
    const float2 coordinateThree =
        clamp((centerTexel + float2(2.0, 2.0)) * inverseBackingTextureSize, minimumCenterCoordinate, maximumCenterCoordinate);
    const float2 coordinateOneTwo =
        clamp((centerTexel + offsetOneTwo) * inverseBackingTextureSize, minimumCenterCoordinate, maximumCenterCoordinate);

    const float weightTop = combinedWeightOneTwo.x * weightZero.y;
    const float weightLeft = weightZero.x * combinedWeightOneTwo.y;
    const float weightCenter = combinedWeightOneTwo.x * combinedWeightOneTwo.y;
    const float weightRight = weightThree.x * combinedWeightOneTwo.y;
    const float weightBottom = combinedWeightOneTwo.x * weightThree.y;
    const float totalWeight = weightTop + weightLeft + weightCenter + weightRight + weightBottom;

    float4 accumulated =
        historyTexture.SampleLevel(float2(coordinateOneTwo.x, coordinateZero.y), 0.0) * weightTop +
        historyTexture.SampleLevel(float2(coordinateZero.x, coordinateOneTwo.y), 0.0) * weightLeft +
        historyTexture.SampleLevel(coordinateOneTwo, 0.0) * weightCenter +
        historyTexture.SampleLevel(float2(coordinateThree.x, coordinateOneTwo.y), 0.0) * weightRight +
        historyTexture.SampleLevel(float2(coordinateOneTwo.x, coordinateThree.y), 0.0) * weightBottom;
    accumulated /= max(totalWeight, 1.0e-5);
    return float4(sanitizeTemporalLinearRadiance(accumulated.rgb), clamp(accumulated.a, 0.0, 32.0));
}

// HDR-safe AMD FidelityFX Robust Contrast-Adaptive Sharpening (RCAS) evaluated in Karis tone-compressed
// space so emissive molten features and solar limbs never suffer negative dark ringing halos.
float3 evaluateRobustContrastAdaptiveSharpening(float3 centerLinearRgb, float3 northLinearRgb, float3 southLinearRgb,
                                                float3 westLinearRgb, float3 eastLinearRgb, float sharpeningStrength) {
    const float3 centerCompressed = applyKarisLuminanceCompression(centerLinearRgb);
    if (sharpeningStrength <= 1.0e-4) {
        return sanitizeTemporalLinearRadiance(centerLinearRgb);
    }
    const float3 northCompressed = applyKarisLuminanceCompression(northLinearRgb);
    const float3 southCompressed = applyKarisLuminanceCompression(southLinearRgb);
    const float3 westCompressed = applyKarisLuminanceCompression(westLinearRgb);
    const float3 eastCompressed = applyKarisLuminanceCompression(eastLinearRgb);

    const float3 minimumFour = min(min(northCompressed, southCompressed), min(westCompressed, eastCompressed));
    const float3 maximumFour = max(max(northCompressed, southCompressed), max(westCompressed, eastCompressed));
    const float3 minimumFive = min(minimumFour, centerCompressed);
    const float3 maximumFive = max(maximumFour, centerCompressed);

    const float3 lowerBoundLobe = minimumFive / max(4.0 * maximumFour, float3(1.0e-5, 1.0e-5, 1.0e-5));
    const float3 upperBoundLobe =
        (float3(1.0, 1.0, 1.0) - maximumFive) / min(4.0 * minimumFour - float3(4.0, 4.0, 4.0), float3(-1.0e-5, -1.0e-5, -1.0e-5));
    const float3 lobePerChannel = max(-lowerBoundLobe, upperBoundLobe);
    const float peakChannelLobe = max(lobePerChannel.r, max(lobePerChannel.g, lobePerChannel.b));
    float lobeWeight = max(-temporalSuperResolutionSharpeningLimit, min(peakChannelLobe, 0.0)) * saturate(sharpeningStrength);

    // FidelityFX RCAS noise attenuation protects fine sub-pixel noise from over-sharpening.
    const float centerLuminance = computeTemporalLuminance(centerCompressed);
    const float northLuminance = computeTemporalLuminance(northCompressed);
    const float southLuminance = computeTemporalLuminance(southCompressed);
    const float westLuminance = computeTemporalLuminance(westCompressed);
    const float eastLuminance = computeTemporalLuminance(eastCompressed);
    const float maximumFiveLuminance =
        max(centerLuminance, max(max(northLuminance, southLuminance), max(westLuminance, eastLuminance)));
    const float minimumFiveLuminance =
        min(centerLuminance, min(min(northLuminance, southLuminance), min(westLuminance, eastLuminance)));
    const float noiseMetric =
        abs(0.25 * (northLuminance + southLuminance + westLuminance + eastLuminance) - centerLuminance) /
        max(maximumFiveLuminance - minimumFiveLuminance, 1.0e-4);
    lobeWeight *= (1.0 - 0.5 * saturate(noiseMetric));

    const float3 neighborSum = northCompressed + southCompressed + westCompressed + eastCompressed;
    const float3 sharpenedCompressed = (neighborSum * lobeWeight + centerCompressed) / (4.0 * lobeWeight + 1.0);
    return invertKarisLuminanceCompression(sharpenedCompressed);
}
