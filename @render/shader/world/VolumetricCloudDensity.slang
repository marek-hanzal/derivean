// Hardware-mipmapped 3D Perlin-Worley volumetric cloud shape and Worley cauliflower erosion density sampling
// with incommensurate oblique-rotated 113 km mesoscale domain warp + weather-bank envelope and zero-fetch reuse.
// References: Perlin (2002); Worley (1996); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "world/CloudMacroFieldCommon.slang"

struct VolumetricCloudStepState {
    float shapeMipLevel;
    float detailMipLevel;
    float detailWeight;
    float detailBillow;
    float3 mesoscaleWarpMeters;
    float mesoscaleEnvelope;
    float3 detailWarpMeters;
};

VolumetricCloudStepState makeDefaultVolumetricCloudStepState() {
    VolumetricCloudStepState state;
    state.shapeMipLevel = 0.0;
    state.detailMipLevel = 0.0;
    state.detailWeight = 0.0;
    state.detailBillow = 0.5;
    state.mesoscaleWarpMeters = float3(0.0, 0.0, 0.0);
    state.mesoscaleEnvelope = 1.0;
    state.detailWarpMeters = float3(0.0, 0.0, 0.0);
    return state;
}

float evaluateVolumetricCloudShapeCharacter(float4 shapeSample, float clampedCoverage, float mesoscaleEnvelope) {
    // Temperate skies favor billowy Perlin-Worley cauliflower domes modulated by the 113 km mesoscale weather-bank
    // envelope; dense overcast transitions smoothly toward closed stratiform decks while staying strictly in [0, 1].
    const float cumulusCharacter = 0.68 * shapeSample.r + 0.22 * shapeSample.b + 0.10 * shapeSample.g;
    const float stratiformCharacter = 0.55 * shapeSample.b + 0.45 * shapeSample.g;
    const float baseCharacter = lerp(cumulusCharacter, stratiformCharacter, smoothstep(0.68, 0.98, clampedCoverage));
    return lerp(
        baseCharacter * (0.42 + 0.58 * mesoscaleEnvelope),
        0.72 + 0.28 * baseCharacter,
        smoothstep(0.88, 1.0, clampedCoverage)
    );
}

float sampleVolumetricCloudMacroShapeField(
    Sampler3D cloudShapeVolume, float3 shearedPositionMeters, float3 shearedUpDirection, float macroField,
    float heightFraction, float clampedCoverage, float localStepMeters, float shapeWeight, float shapeMipLevel,
    float3 mesoscaleWarpMeters, float mesoscaleEnvelope, out float4 shapeSampleOut
) {
    const float verticalStackScale = 0.16 * (1.0 - smoothstep(180.0, 420.0, localStepMeters));
    const float3 shapeSampleCoordinates =
        mul(cloudShapeRotationMatrix, shearedPositionMeters + mesoscaleWarpMeters) *
            volumetricCloudShapeInverseRepeatPerMeter +
        shearedUpDirection * (heightFraction * verticalStackScale) + float3(0.08, 0.42, 0.16);
    shapeSampleOut = cloudShapeVolume.SampleLevel(shapeSampleCoordinates, shapeMipLevel);
    const float shapeCharacter =
        evaluateVolumetricCloudShapeCharacter(shapeSampleOut, clampedCoverage, mesoscaleEnvelope);
    return lerp(macroField, 0.60 * macroField + 0.40 * shapeCharacter, shapeWeight);
}

// Evaluates 3D volumetric cloud density from hardware-mipmapped tileable 64^3 Perlin-Worley shape (37 km oblique
// repeat warped by a 113 km oblique mesoscale bank) and 64^3 Worley fractal cauliflower detail (3.2 km oblique repeat)
// with exact clear-sky early-out, dome-tapered cumulus crowns, step-Nyquist hardware LOD filtering, monotonic
// Schneider-Vos (2015) erosion, and exported warp/billow state for zero-extra-fetch shadow and relief probes.
float evaluateVolumetricCloudDensity3D(
    Sampler3D cloudShapeVolume, Sampler3D cloudDetailVolume,
    float3 shearedPositionMeters, float3 shearedUpDirection, float macroField, float heightFraction,
    float cloudCoverage, float coverageThreshold, float pixelFootprintMeters, float localStepMeters,
    bool includeMicroDetail, out VolumetricCloudStepState stepStateOut
) {
    stepStateOut = makeDefaultVolumetricCloudStepState();
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const float verticalWeight = evaluateCloudVerticalProfile(heightFraction, macroField);
    if (verticalWeight <= 1.0e-4) {
        return 0.0;
    }

    const float clampedCoverage = saturate(cloudCoverage);
    const float domeTaper = evaluateCloudDomeFieldTaper(heightFraction, macroField, clampedCoverage, localStepMeters);
    const float longitudinalFootprintMeters = max(pixelFootprintMeters, localStepMeters * 0.85);
    const float shapeWeight = 1.0 - smoothstep(14000.0, 32000.0, longitudinalFootprintMeters);
    // Exact upper bound (shapeCharacter <= 1.0) skips all 3D texture fetches across clear air.
    const float maximumPossibleField = lerp(macroField, 0.60 * macroField + 0.40, shapeWeight) * domeTaper;
    if (maximumPossibleField <= coverageThreshold) {
        return 0.0;
    }

    float combinedField = macroField;
    if (shapeWeight > 0.005) {
        // Strictly monotonic step-Nyquist hardware LOD smooths 15..70 km grazing horizon decks (zero vertical slicing)
        // while capping cleanly at MIP 3.85 so 185+ km limb decks never wash out to flat MIP 5-6 gray.
        const float shapeFootprintMeters = max(pixelFootprintMeters * 1.35, localStepMeters * 0.96);
        stepStateOut.shapeMipLevel =
            clamp(log2(max(shapeFootprintMeters / volumetricCloudShapeTexelMeters, 1.0)) + 0.40, 0.0, 3.85);
        // 1 L1-cached low-mip mesoscale fetch at incommensurate 113 km oblique period drives both true 3D +/-11 km
        // domain warp and mesoscale weather-bank envelope modulation (reused at zero fetch cost in shadows).
        // Capped at MIP 2.5 (~10 km texels, 16^3 L1-resident) so period-3/5/10 banks never wash out at horizon range.
        const float mesoscaleMipLevel =
            clamp(log2(max(shapeFootprintMeters / volumetricCloudMesoscaleTexelMeters, 1.0)) + 1.0, 1.0, 2.5);
        const float3 mesoscaleSampleCoordinates =
            mul(cloudMesoscaleRotationMatrix, shearedPositionMeters) * volumetricCloudMesoscaleInverseRepeatPerMeter +
            float3(0.31, 0.17, 0.59);
        const float4 mesoscaleSample = cloudShapeVolume.SampleLevel(mesoscaleSampleCoordinates, mesoscaleMipLevel);
        stepStateOut.mesoscaleWarpMeters =
            (float3(mesoscaleSample.g, mesoscaleSample.a, mesoscaleSample.b) - 0.5) * 22000.0;
        stepStateOut.mesoscaleEnvelope =
            lerp(0.55 * mesoscaleSample.g + 0.45 * mesoscaleSample.a, 1.0, smoothstep(0.85, 1.0, clampedCoverage));

        float4 shapeSample = float4(0.5, 0.5, 0.5, 0.5);
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shearedPositionMeters, shearedUpDirection, macroField, heightFraction, clampedCoverage,
            localStepMeters, shapeWeight, stepStateOut.shapeMipLevel, stepStateOut.mesoscaleWarpMeters,
            stepStateOut.mesoscaleEnvelope, shapeSample
        );
        stepStateOut.detailWarpMeters = (shapeSample.gab - 0.5) * 2000.0;
    }

    const float domeCombinedField = combinedField * domeTaper;
    const float baseContrastDivisor = max(1.0 - coverageThreshold, 0.12);
    float density = saturate((domeCombinedField - coverageThreshold) / baseContrastDivisor) * verticalWeight;
    const float cumulusDetailAllowance = 1.0 - smoothstep(0.75, 0.95, clampedCoverage);
    if (includeMicroDetail && density > 0.0 && cumulusDetailAllowance > 0.01 && localStepMeters < 560.0) {
        // Crisp MIP 0-1 64^3 Worley cauliflower florets rotated obliquely and warped by shapeSample.gab (0 extra fetches).
        stepStateOut.detailWeight = cumulusDetailAllowance * (1.0 - smoothstep(200.0, 560.0, localStepMeters));
        const float detailFootprintMeters = max(pixelFootprintMeters * 2.0, localStepMeters * 0.28);
        stepStateOut.detailMipLevel =
            clamp(log2(max(detailFootprintMeters / volumetricCloudDetailTexelMeters, 1.0)), 0.0, 6.0);
        const float3 detailSampleCoordinates =
            mul(cloudDetailRotationMatrix, shearedPositionMeters + stepStateOut.detailWarpMeters) *
            volumetricCloudDetailInverseRepeatPerMeter;
        const float3 detailSample = cloudDetailVolume.SampleLevel(
            detailSampleCoordinates, stepStateOut.detailMipLevel
        ).rgb;
        // Bounded-derivative strictly monotonic Schneider-Vos cauliflower carving (zero halo rings).
        stepStateOut.detailBillow = lerp(detailSample.r, 0.78 * detailSample.r + 0.22 * detailSample.b, 0.20);
        const float erosionStrength = lerp(0.66, 0.18, clampedCoverage) * stepStateOut.detailWeight;
        const float heightErosionWeight = lerp(0.62, 1.0, heightFraction);
        const float erosion = (1.0 - stepStateOut.detailBillow) * erosionStrength * heightErosionWeight;
        density = saturate(density - erosion * (0.45 + 0.55 * density));
    }
    return density;
}

// Fast 1-fetch L1-cached mipmapped 3D Perlin-Worley shadow density reusing primary step mesoscale warp and envelope.
float evaluateVolumetricCloudShadowDensity3D(
    Sampler3D cloudShapeVolume, float3 shadowShearedPositionMeters, float3 shearedUpDirection, float macroField,
    float heightFraction, float cloudCoverage, float coverageThreshold, float longitudinalFootprintMeters,
    float localStepMeters, float shadowMipLevel, float3 mesoscaleWarpMeters, float mesoscaleEnvelope
) {
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const float verticalWeight = evaluateCloudVerticalProfile(heightFraction, macroField);
    if (verticalWeight <= 1.0e-4) {
        return 0.0;
    }
    const float clampedCoverage = saturate(cloudCoverage);
    const float domeTaper = evaluateCloudDomeFieldTaper(heightFraction, macroField, clampedCoverage, localStepMeters);
    const float shapeWeight = 1.0 - smoothstep(14000.0, 32000.0, longitudinalFootprintMeters);
    float combinedField = macroField;
    if (shapeWeight > 0.005) {
        float4 unusedShapeSample;
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shadowShearedPositionMeters, shearedUpDirection, macroField, heightFraction,
            clampedCoverage, localStepMeters, shapeWeight, min(shadowMipLevel, 6.0), mesoscaleWarpMeters,
            mesoscaleEnvelope, unusedShapeSample
        );
    }
    const float domeCombinedField = combinedField * domeTaper;
    const float baseContrastDivisor = max(1.0 - coverageThreshold, 0.12);
    return saturate((domeCombinedField - coverageThreshold) / baseContrastDivisor) * verticalWeight;
}
