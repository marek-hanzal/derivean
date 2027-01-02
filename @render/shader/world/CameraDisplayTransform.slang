#pragma once

// Shared 16.5 EV AgX display transform (Troy Sobotka 2022-2024, see docs/credits.md).
static const float3x3 agxSrgbToRec2020Matrix = float3x3(
    0.6274, 0.3293, 0.0433,
    0.0691, 0.9195, 0.0113,
    0.0164, 0.0880, 0.8956
);
static const float3x3 agxRec2020ToSrgbMatrix = float3x3(
    1.6605, -0.5876, -0.0728,
    -0.1246, 1.1329, -0.0083,
    -0.0182, -0.1006, 1.1187
);
static const float3x3 agxInsetMatrix = float3x3(
    0.856627153315983, 0.0951212405381588, 0.0482516061458583,
    0.137318972929847, 0.761241990602591,  0.101439036467562,
    0.11189821299995,  0.0767994186031903, 0.811302368396859
);
static const float3x3 agxOutsetMatrix = float3x3(
    1.1271005818144368, -0.11060664309660323, -0.016493938717834573,
    -0.1413297634984383, 1.157823702216272,   -0.016493938717834257,
    -0.14132976349843826, -0.11060664309660294, 1.2519364065950405
);
static const float agxMinimumExposureValue = -12.47393;
static const float agxMaximumExposureValue = 4.026069;

static const uint agxLookPresetPunchy = 0u;
static const uint agxLookPresetNeutral = 1u;

float3 evaluateAgxContrastCurve(float3 logEncodedColor) {
    const float3 squared = logEncodedColor * logEncodedColor;
    const float3 fourthPower = squared * squared;
    return 15.5 * fourthPower * squared
         - 40.14 * fourthPower * logEncodedColor
         + 31.96 * fourthPower
         - 6.868 * squared * logEncodedColor
         + 0.4298 * squared
         + 0.1191 * logEncodedColor
         - 0.00232;
}

float3 evaluateAgxLogInsetCoordinate(float3 exposedLinearRadiance) {
    float3 workingColor = max(exposedLinearRadiance, float3(0.0, 0.0, 0.0));
    workingColor = mul(agxSrgbToRec2020Matrix, workingColor);
    workingColor = mul(agxInsetMatrix, workingColor);
    workingColor = max(workingColor, float3(1.0e-10, 1.0e-10, 1.0e-10));
    workingColor = log2(workingColor);
    return saturate((workingColor - agxMinimumExposureValue) / (agxMaximumExposureValue - agxMinimumExposureValue));
}

float3 evaluateAgxDisplayFromLogInset(float3 normalizedLogInsetCoordinate, uint lookPreset) {
    float3 workingColor = evaluateAgxContrastCurve(saturate(normalizedLogInsetCoordinate));
    if (lookPreset == agxLookPresetPunchy) {
        // Troy Sobotka subtle AgX Punchy CDL look in AgX display space (preserves crisp stars while rendering
        // incandescent blackbody emission cleanly without muddy desaturation).
        const float3 punchyPower = float3(1.26, 1.26, 1.26);
        const float punchySaturation = 1.35;
        workingColor = select(
            workingColor > float3(1.0e-7, 1.0e-7, 1.0e-7),
            pow(max(workingColor, float3(1.0e-7, 1.0e-7, 1.0e-7)), punchyPower),
            float3(0.0, 0.0, 0.0));
        const float punchyLuminance = dot(workingColor, float3(0.2126, 0.7152, 0.0722));
        workingColor =
            max(punchyLuminance + punchySaturation * (workingColor - punchyLuminance), float3(0.0, 0.0, 0.0));
    }
    workingColor = mul(agxOutsetMatrix, workingColor);
    workingColor = select(
        workingColor > float3(1.0e-7, 1.0e-7, 1.0e-7),
        pow(max(workingColor, float3(1.0e-7, 1.0e-7, 1.0e-7)), float3(2.2, 2.2, 2.2)),
        float3(0.0, 0.0, 0.0));
    workingColor = mul(agxRec2020ToSrgbMatrix, workingColor);
    return saturate(workingColor);
}

float3 applyAgxToneMappingWithLook(float3 linearRadiance, float exposureScale, uint lookPreset) {
    const float3 exposedRadiance = max(linearRadiance * exposureScale, float3(0.0, 0.0, 0.0));
    return evaluateAgxDisplayFromLogInset(evaluateAgxLogInsetCoordinate(exposedRadiance), lookPreset);
}

float3 applyAgxToneMapping(float3 linearRadiance, float exposureScale) {
    return applyAgxToneMappingWithLook(linearRadiance, exposureScale, agxLookPresetPunchy);
}

float3 encodeLinearToSrgb(float3 linearColor) {
    const float3 lowSegment = linearColor * 12.92;
    const float3 highSegment =
        1.055 * pow(max(linearColor, float3(0.0031308, 0.0031308, 0.0031308)), float3(1.0 / 2.4, 1.0 / 2.4, 1.0 / 2.4)) -
        0.055;
    return select(linearColor <= 0.0031308, lowSegment, highSegment);
}

// IEC 61966-2-1 sRGB EOTF (exact inverse of encodeLinearToSrgb on [0, 1]).
float3 decodeSrgbToLinear(float3 encodedSrgb) {
    const float3 clampedSrgb = saturate(encodedSrgb);
    const float3 lowSegment = clampedSrgb / 12.92;
    const float3 highSegment =
        pow(max((clampedSrgb + 0.055) / 1.055, float3(1.0e-6, 1.0e-6, 1.0e-6)), float3(2.4, 2.4, 2.4));
    return select(clampedSrgb <= 0.04045, lowSegment, highSegment);
}

// Deterministic screen-space Interleaved Gradient Noise (Jiménez 2014, see docs/credits.md).
float evaluateInterleavedGradientNoise(float2 pixelCoordinates) {
    const float3 interleavedConstants = float3(0.06711056, 0.00583715, 52.9829189);
    return frac(interleavedConstants.z * frac(dot(floor(pixelCoordinates), interleavedConstants.xy)));
}

// Sub-bit symmetric Interleaved Gradient Noise dithering (+/-0.5 / 255.0) before 8-bit sRGB output
// breaks up concentric dark-sky and solar-halo banding while preserving exact 0.0 and 1.0 endpoints.
float3 encodeLinearToDitheredSrgb(float3 linearColor, float2 pixelCoordinates) {
    const float3 encodedSrgb = encodeLinearToSrgb(linearColor);
    const float centeredDitherOffset = (evaluateInterleavedGradientNoise(pixelCoordinates) - 0.5) / 255.0;
    return saturate(encodedSrgb + float3(centeredDitherOffset, centeredDitherOffset, centeredDitherOffset));
}
