#pragma once

#include "world/CameraDisplayTransform.slang"

// Physically principled HDR display output transforms shared by FilmicComposite, InterfaceOverlay, and ThermalGlobe:
// - ITU-R BT.2087 / BT.2100-2 Rec.709 <-> Rec.2020 linear primary conversion (D65 white point)
// - SMPTE ST 2084:2014 / ITU-R BT.2100-2 Perceptual Quantizer (PQ) OETF (0..10,000 cd/m^2)
// - IEC 61966-2-1 sRGB EOTF (for SDR paper-white UI compositing onto HDR swapchains)
// - C1-continuous HDR AgX highlight rolloff (Sobotka 2022-2024 inset/outset path-to-white anchored to SDR mid-gray)
// See docs/credits.md.

static const uint displayOutputModeStandardDynamicRange = 0u;
static const uint displayOutputModeAppleExtendedDynamicRange = 1u;
static const uint displayOutputModeHdr10PqRec2020 = 2u;

// Exact ITU-R BT.2087 / BT.2100-2 linear RGB primary conversion matrices (shared CIE D65 white point).
static const float3x3 rec709ToRec2020Matrix = float3x3(
    0.627404, 0.329282, 0.043313,
    0.069097, 0.919540, 0.011361,
    0.016391, 0.088013, 0.895596
);
static const float3x3 rec2020ToRec709Matrix = float3x3(
    1.660491, -0.587641, -0.072850,
    -0.124550, 1.132900, -0.008349,
    -0.018151, -0.100579, 1.118730
);

// Exact rational constants for SMPTE ST 2084:2014 / ITU-R BT.2100-2 PQ OETF.
static const float smpteSt2084ExponentM1 = 2610.0 / 16384.0;
static const float smpteSt2084ExponentM2 = (2523.0 / 4096.0) * 128.0;
static const float smpteSt2084CoefficientC1 = 3424.0 / 4096.0;
static const float smpteSt2084CoefficientC2 = (2413.0 / 4096.0) * 32.0;
static const float smpteSt2084CoefficientC3 = (2392.0 / 4096.0) * 32.0;
static const float smpteSt2084ReferencePeakNits = 10000.0;

// Exact C1 anchor values and derivatives of our SDR AgX curve at 18% middle gray (0.18 linear inset radiance).
static const float agxHdrMidGrayAnchor = 0.18;
static const float agxHdrPunchyAnchorValue = 0.14376299;
static const float agxHdrPunchyAnchorSlope = 0.80178119;
static const float agxHdrNeutralAnchorValue = 0.21451909;
static const float agxHdrNeutralAnchorSlope = 0.94952012;

// Encodes absolute Rec.2020 linear luminance in cd/m^2 (nits) to normalized SMPTE ST 2084 PQ code values in [0, 1].
float3 encodeNitsToPqSt2084(float3 linearLuminanceNits) {
    const float3 finiteNits = select(isfinite(linearLuminanceNits), linearLuminanceNits, float3(0.0, 0.0, 0.0));
    const float3 normalizedLinear = clamp(finiteNits / smpteSt2084ReferencePeakNits,
                                          float3(0.0, 0.0, 0.0), float3(1.0, 1.0, 1.0));
    const float3 safePositive = max(normalizedLinear, float3(1.0e-12, 1.0e-12, 1.0e-12));
    const float3 powerM1 = pow(safePositive, float3(smpteSt2084ExponentM1, smpteSt2084ExponentM1, smpteSt2084ExponentM1));
    const float3 numerator = smpteSt2084CoefficientC1 + smpteSt2084CoefficientC2 * powerM1;
    const float3 denominator = 1.0 + smpteSt2084CoefficientC3 * powerM1;
    const float3 encoded = pow(max(numerator / denominator, float3(1.0e-12, 1.0e-12, 1.0e-12)),
                               float3(smpteSt2084ExponentM2, smpteSt2084ExponentM2, smpteSt2084ExponentM2));
    return select(normalizedLinear > float3(0.0, 0.0, 0.0), saturate(encoded), float3(0.0, 0.0, 0.0));
}

float evaluateAgxHighDynamicRangeScalar(float insetChannel, float headroomLinear, uint lookPreset) {
    if (!isfinite(insetChannel) || insetChannel <= 0.0) {
        return 0.0;
    }
    if (insetChannel <= agxHdrMidGrayAnchor) {
        const float normalizedLog = saturate((log2(max(insetChannel, 1.0e-10)) - agxMinimumExposureValue) /
                                             (agxMaximumExposureValue - agxMinimumExposureValue));
        float perceptual = max(evaluateAgxContrastCurve(float3(normalizedLog, normalizedLog, normalizedLog)).x, 0.0);
        if (perceptual <= 1.0e-7) {
            return 0.0;
        }
        if (lookPreset == agxLookPresetPunchy) {
            perceptual = pow(perceptual, 1.26);
        }
        return pow(perceptual, 2.2);
    }
    const bool usePunchy = (lookPreset == agxLookPresetPunchy);
    const float anchorValue = usePunchy ? agxHdrPunchyAnchorValue : agxHdrNeutralAnchorValue;
    const float anchorSlope = usePunchy ? agxHdrPunchyAnchorSlope : agxHdrNeutralAnchorSlope;
    const float headroomSpan = max(headroomLinear - anchorValue, 1.0e-4);
    const float normalizedExcess = (anchorSlope * (insetChannel - agxHdrMidGrayAnchor)) / headroomSpan;
    return anchorValue + headroomSpan * (normalizedExcess / (1.0 + normalizedExcess));
}

// Evaluates C1-continuous AgX HDR display radiance in linear Rec.2020 paper-white units [0, headroomLinear],
// matching SDR AgX shadows and mid-gray while rolling highlights smoothly toward display peak headroom.
float3 evaluateAgxHighDynamicRangeRec2020(float3 exposedLinearRec709, float headroomLinear, uint lookPreset) {
    const float safeHeadroom = clamp(isfinite(headroomLinear) ? headroomLinear : 1.0, 1.0, 20.0);
    const float3 safeInput =
        max(select(isfinite(exposedLinearRec709), exposedLinearRec709, float3(0.0, 0.0, 0.0)), float3(0.0, 0.0, 0.0));
    const float3 rec2020Working = max(mul(rec709ToRec2020Matrix, safeInput), float3(0.0, 0.0, 0.0));
    const float3 insetWorking = max(mul(agxInsetMatrix, rec2020Working), float3(0.0, 0.0, 0.0));

    const float3 mappedLinear = float3(
        evaluateAgxHighDynamicRangeScalar(insetWorking.r, safeHeadroom, lookPreset),
        evaluateAgxHighDynamicRangeScalar(insetWorking.g, safeHeadroom, lookPreset),
        evaluateAgxHighDynamicRangeScalar(insetWorking.b, safeHeadroom, lookPreset));

    const float inverseHeadroom = 1.0 / safeHeadroom;
    const float inverseDisplayGamma = 1.0 / 2.2;
    const float3 normalizedLinear = max(mappedLinear * inverseHeadroom, float3(0.0, 0.0, 0.0));
    float3 perceptualNormalized = select(
        normalizedLinear > float3(1.0e-7, 1.0e-7, 1.0e-7),
        pow(max(normalizedLinear, float3(1.0e-7, 1.0e-7, 1.0e-7)),
            float3(inverseDisplayGamma, inverseDisplayGamma, inverseDisplayGamma)),
        float3(0.0, 0.0, 0.0));
    if (lookPreset == agxLookPresetPunchy) {
        // Retain Punchy mid-tone chroma while smoothly tapering extra saturation near peak headroom so intense
        // incandescent and solar emitters follow AgX's natural path-to-white without overshooting peak luminance.
        const float perceptualLuminance = dot(perceptualNormalized, float3(0.2126, 0.7152, 0.0722));
        const float highlightHeadroomFraction = saturate((1.0 - perceptualLuminance) / 0.35);
        const float smoothTaper = highlightHeadroomFraction * highlightHeadroomFraction *
                                  (3.0 - 2.0 * highlightHeadroomFraction);
        const float effectiveSaturation = 1.0 + 0.35 * smoothTaper;
        perceptualNormalized = max(
            perceptualLuminance + effectiveSaturation * (perceptualNormalized - perceptualLuminance),
            float3(0.0, 0.0, 0.0));
    }
    const float3 outsetNormalized = saturate(mul(agxOutsetMatrix, perceptualNormalized));
    return select(
        outsetNormalized > float3(1.0e-7, 1.0e-7, 1.0e-7),
        pow(max(outsetNormalized, float3(1.0e-7, 1.0e-7, 1.0e-7)), float3(2.2, 2.2, 2.2)),
        float3(0.0, 0.0, 0.0)) * safeHeadroom;
}

// Projects Rec.2020 linear HDR radiance into extended linear Rec.709 [0, headroomLinear] for Apple EDR RGBA16F
// along constant-luminance hue lines, guaranteeing strict monotonicity, exact CIE Y preservation, and zero clip.
float3 projectRec2020ToExtendedRec709(float3 rec2020Linear, float headroomLinear) {
    const float safeHeadroom = clamp(isfinite(headroomLinear) ? headroomLinear : 1.0, 1.0, 20.0);
    const float3 candidateRec709 = mul(rec2020ToRec709Matrix, rec2020Linear);
    const float luminance = clamp(dot(candidateRec709, float3(0.2126, 0.7152, 0.0722)), 0.0, safeHeadroom);
    const float minimumChannel = min(candidateRec709.r, min(candidateRec709.g, candidateRec709.b));
    const float maximumChannel = max(candidateRec709.r, max(candidateRec709.g, candidateRec709.b));
    float gamutScale = 1.0;
    if (minimumChannel < 0.0 && luminance > 1.0e-6) {
        gamutScale = min(gamutScale, luminance / (luminance - minimumChannel));
    }
    if (maximumChannel > safeHeadroom && (safeHeadroom - luminance) > 1.0e-6) {
        gamutScale = min(gamutScale, (safeHeadroom - luminance) / (maximumChannel - luminance));
    }
    const float3 projected = float3(luminance, luminance, luminance) + gamutScale * (candidateRec709 - luminance);
    return clamp(projected, float3(0.0, 0.0, 0.0), float3(safeHeadroom, safeHeadroom, safeHeadroom));
}

// Converts a gamma-encoded sRGB color in [0, 1] for direct output onto the active swapchain display transfer function:
// - StandardDynamicRange: passes gamma sRGB through unchanged
// - AppleExtendedDynamicRange: decodes sRGB to linear Rec.709 (1.0 = paper white)
// - Hdr10PqRec2020: converts to Rec.2020 SMPTE ST 2084 PQ anchored at paperWhiteLuminanceNits with endpoint-safe
//   10-bit Interleaved Gradient Noise dithering to prevent dark-ramp banding without shifting exact 0.0 / 1.0 codes.
float3 encodeStandardDynamicRangeColorForDisplayOutput(
    float3 encodedStandardDynamicRangeColor, uint displayOutputMode, float paperWhiteLuminanceNits,
    float2 pixelCoordinates, bool applyTenBitPerceptualQuantizerDither = true
) {
    if (displayOutputMode == displayOutputModeStandardDynamicRange) {
        return encodedStandardDynamicRangeColor;
    }
    const float3 linearRec709Color = decodeSrgbToLinear(encodedStandardDynamicRangeColor);
    if (displayOutputMode == displayOutputModeAppleExtendedDynamicRange) {
        return linearRec709Color;
    }
    const float clampedPaperWhiteNits = clamp(paperWhiteLuminanceNits, 80.0, 500.0);
    const float3 linearRec2020Color =
        max(mul(rec709ToRec2020Matrix, linearRec709Color), float3(0.0, 0.0, 0.0));
    const float3 encodedPerceptualQuantizer = encodeNitsToPqSt2084(linearRec2020Color * clampedPaperWhiteNits);
    if (!applyTenBitPerceptualQuantizerDither) {
        return encodedPerceptualQuantizer;
    }
    const float centeredDitherOffset = (evaluateInterleavedGradientNoise(pixelCoordinates) - 0.5) / 1023.0;
    const float3 endpointDistance = min(encodedPerceptualQuantizer, 1.0 - encodedPerceptualQuantizer);
    const float3 endpointMask =
        select(endpointDistance > float3(0.0, 0.0, 0.0), float3(1.0, 1.0, 1.0), float3(0.0, 0.0, 0.0));
    return saturate(encodedPerceptualQuantizer + centeredDitherOffset * endpointMask);
}
