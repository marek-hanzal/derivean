// Hardware-mipmapped 3D Perlin-Worley volumetric cloud shape and Worley cauliflower erosion density sampling
// with incommensurate oblique-rotated 113 km mesoscale domain warp + weather-bank envelope and zero-fetch reuse.
// References: Perlin (2002); Worley (1996); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "world/CloudMacroFieldCommon.slang"

struct VolumetricCloudStepState {
    half shapeMipLevel;
    half detailMipLevel;
    half detailWeight;
    half detailBillow;
    float3 mesoscaleWarpMeters;
    half mesoscaleEnvelope;
    float3 detailWarpMeters;
};

VolumetricCloudStepState makeDefaultVolumetricCloudStepState() {
    VolumetricCloudStepState state;
    state.shapeMipLevel = half(0.0h);
    state.detailMipLevel = half(0.0h);
    state.detailWeight = half(0.0h);
    state.detailBillow = half(0.5h);
    state.mesoscaleWarpMeters = float3(0.0, 0.0, 0.0);
    state.mesoscaleEnvelope = half(1.0h);
    state.detailWarpMeters = float3(0.0, 0.0, 0.0);
    return state;
}

half evaluateVolumetricCloudShapeCharacter(half4 shapeSample, half clampedCoverage, half mesoscaleEnvelope) {
    // Temperate skies favor billowy Perlin-Worley cauliflower domes modulated by the 113 km mesoscale weather-bank
    // envelope; dense overcast transitions smoothly toward closed stratiform decks while staying strictly in [0, 1].
    const half cumulusCharacter = half(0.68h) * shapeSample.r + half(0.22h) * shapeSample.b + half(0.10h) * shapeSample.g;
    const half stratiformCharacter = half(0.55h) * shapeSample.b + half(0.45h) * shapeSample.g;
    const half baseCharacter = lerp(cumulusCharacter, stratiformCharacter, smoothstep(half(0.68h), half(0.98h), clampedCoverage));
    return lerp(
        baseCharacter * (half(0.42h) + half(0.58h) * mesoscaleEnvelope),
        half(0.72h) + half(0.28h) * baseCharacter,
        smoothstep(half(0.88h), half(1.0h), clampedCoverage)
    );
}

half sampleVolumetricCloudMacroShapeField(
    Sampler3D<half4> cloudShapeVolume, float3 shearedPositionMeters, float3 shearedUpDirection, half macroField,
    half heightFraction, half clampedCoverage, float localStepMeters, half shapeWeight, float shapeMipLevel,
    float3 mesoscaleWarpMeters, half mesoscaleEnvelope, out half4 shapeSampleOut
) {
    const float verticalStackScale = 0.16 * (1.0 - smoothstep(180.0, 420.0, localStepMeters));
    const float3 shapeSampleCoordinates =
        mul(cloudShapeRotationMatrix, shearedPositionMeters + mesoscaleWarpMeters) *
            volumetricCloudShapeInverseRepeatPerMeter +
        shearedUpDirection * (float(heightFraction) * verticalStackScale) + float3(0.08, 0.42, 0.16);
    shapeSampleOut = cloudShapeVolume.SampleLevel(shapeSampleCoordinates, shapeMipLevel);
    const half shapeCharacter =
        evaluateVolumetricCloudShapeCharacter(shapeSampleOut, clampedCoverage, mesoscaleEnvelope);
    return lerp(macroField, half(0.60h) * macroField + half(0.40h) * shapeCharacter, shapeWeight);
}

// Evaluates 3D volumetric cloud density from hardware-mipmapped tileable 64^3 Perlin-Worley shape (37 km oblique
// repeat warped by a 113 km oblique mesoscale bank) and 64^3 Worley fractal cauliflower detail (3.2 km oblique repeat)
// with exact clear-sky early-out, dome-tapered cumulus crowns, step-Nyquist hardware LOD filtering, monotonic
// Schneider-Vos (2015) erosion, and exported warp/billow state for zero-extra-fetch shadow and relief probes.
float evaluateVolumetricCloudDensity3D(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume,
    float3 shearedPositionMeters, float3 shearedUpDirection, float macroField, float heightFraction,
    float cloudCoverage, float coverageThreshold, float pixelFootprintMeters, float localStepMeters,
    bool includeMicroDetail, out VolumetricCloudStepState stepStateOut
) {
    stepStateOut = makeDefaultVolumetricCloudStepState();
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const half verticalWeight = half(evaluateCloudVerticalProfile(heightFraction, macroField));
    if (verticalWeight <= half(1.0e-4h)) {
        return 0.0;
    }

    const half clampedCoverage = half(saturate(cloudCoverage));
    const half domeTaper = half(evaluateCloudDomeFieldTaper(heightFraction, macroField, float(clampedCoverage), localStepMeters));
    const float longitudinalFootprintMeters = max(pixelFootprintMeters, localStepMeters * 0.85);
    const half shapeWeight = half(1.0 - smoothstep(14000.0, 32000.0, longitudinalFootprintMeters));
    const half macroFieldHalf = half(macroField);
    const half coverageThresholdHalf = half(coverageThreshold);
    // Exact upper bound (shapeCharacter <= 1.0) skips all 3D texture fetches across clear air.
    const half maximumPossibleField = lerp(macroFieldHalf, half(0.60h) * macroFieldHalf + half(0.40h), shapeWeight) * domeTaper;
    if (maximumPossibleField <= coverageThresholdHalf) {
        return 0.0;
    }

    half combinedField = macroFieldHalf;
    if (shapeWeight > half(0.005h)) {
        // Strictly monotonic step-Nyquist hardware LOD smooths 15..70 km grazing horizon decks (zero vertical slicing)
        // while capping cleanly at MIP 3.85 so 185+ km limb decks never wash out to flat MIP 5-6 gray.
        const float shapeFootprintMeters = max(pixelFootprintMeters * 1.35, localStepMeters * 0.96);
        const float shapeMipLevelFloat =
            clamp(log2(max(shapeFootprintMeters / volumetricCloudShapeTexelMeters, 1.0)) + 0.40, 0.0, 3.85);
        stepStateOut.shapeMipLevel = half(shapeMipLevelFloat);
        // 1 L1-cached low-mip mesoscale fetch at incommensurate 113 km oblique period drives both true 3D +/-11 km
        // domain warp and mesoscale weather-bank envelope modulation (reused at zero fetch cost in shadows).
        // Capped at MIP 2.5 (~10 km texels, 16^3 L1-resident) so period-3/5/10 banks never wash out at horizon range.
        const float mesoscaleMipLevel =
            clamp(log2(max(shapeFootprintMeters / volumetricCloudMesoscaleTexelMeters, 1.0)) + 1.0, 1.0, 2.5);
        const float3 mesoscaleSampleCoordinates =
            mul(cloudMesoscaleRotationMatrix, shearedPositionMeters) * volumetricCloudMesoscaleInverseRepeatPerMeter +
            float3(0.31, 0.17, 0.59);
        const half4 mesoscaleSample = cloudShapeVolume.SampleLevel(mesoscaleSampleCoordinates, mesoscaleMipLevel);
        stepStateOut.mesoscaleWarpMeters =
            (float3(mesoscaleSample.g, mesoscaleSample.a, mesoscaleSample.b) - 0.5) * 22000.0;
        stepStateOut.mesoscaleEnvelope = lerp(
            half(0.55h) * mesoscaleSample.g + half(0.45h) * mesoscaleSample.a,
            half(1.0h),
            smoothstep(half(0.85h), half(1.0h), clampedCoverage)
        );

        half4 shapeSample = half4(0.5h, 0.5h, 0.5h, 0.5h);
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shearedPositionMeters, shearedUpDirection, macroFieldHalf, half(heightFraction),
            clampedCoverage, localStepMeters, shapeWeight, shapeMipLevelFloat, stepStateOut.mesoscaleWarpMeters,
            stepStateOut.mesoscaleEnvelope, shapeSample
        );
        stepStateOut.detailWarpMeters = (float3(shapeSample.gab) - 0.5) * 2000.0;
    }

    const half domeCombinedField = combinedField * domeTaper;
    const half baseContrastDivisor = max(half(1.0h) - coverageThresholdHalf, half(0.12h));
    half density = saturate((domeCombinedField - coverageThresholdHalf) / baseContrastDivisor) * verticalWeight;
    const half cumulusDetailAllowance = half(1.0h) - smoothstep(half(0.75h), half(0.95h), clampedCoverage);
    if (includeMicroDetail && density > half(0.0h) && cumulusDetailAllowance > half(0.01h) && localStepMeters < 560.0) {
        // Crisp MIP 0-1 64^3 Worley cauliflower florets rotated obliquely and warped by shapeSample.gab (0 extra fetches).
        stepStateOut.detailWeight = cumulusDetailAllowance * half(1.0 - smoothstep(200.0, 560.0, localStepMeters));
        const float detailFootprintMeters = max(pixelFootprintMeters * 2.0, localStepMeters * 0.28);
        const float detailMipLevelFloat =
            clamp(log2(max(detailFootprintMeters / volumetricCloudDetailTexelMeters, 1.0)), 0.0, 6.0);
        stepStateOut.detailMipLevel = half(detailMipLevelFloat);
        const float3 detailSampleCoordinates =
            mul(cloudDetailRotationMatrix, shearedPositionMeters + stepStateOut.detailWarpMeters) *
            volumetricCloudDetailInverseRepeatPerMeter;
        const half3 detailSample = cloudDetailVolume.SampleLevel(
            detailSampleCoordinates, detailMipLevelFloat
        ).rgb;
        // Bounded-derivative strictly monotonic Schneider-Vos cauliflower carving (zero halo rings).
        stepStateOut.detailBillow = lerp(detailSample.r, half(0.78h) * detailSample.r + half(0.22h) * detailSample.b, half(0.20h));
        const half erosionStrength = lerp(half(0.66h), half(0.18h), clampedCoverage) * stepStateOut.detailWeight;
        const half heightErosionWeight = lerp(half(0.62h), half(1.0h), half(heightFraction));
        const half erosion = (half(1.0h) - stepStateOut.detailBillow) * erosionStrength * heightErosionWeight;
        density = saturate(density - erosion * (half(0.45h) + half(0.55h) * density));
    }
    return float(density);
}

// Composes 3D GPU advected orographic/impulse density and interactive wake carving with the planetary procedural
// cloud density while preserving continuous morphological progression (stratocumulus -> cumulus -> cumulonimbus anvil).
float composeAdvectedAndAnvilVolumetricCloudDensity(
    float baseProceduralDensity, float macroField, float heightFraction, float cloudCoverage,
    float advectedOrographicDensity, float advectedUpdraftAndCarveSignal
) {
    // Positive updraft/moisture signal elevates convective towers into spreading tropopause anvil caps;
    // negative wake/foehn signal carves clean tunnels through clouds (flight wake, shockwave, leeward drying).
    const float convectiveCoreStrength =
        smoothstep(0.74, 0.96, macroField + 0.32 * max(advectedUpdraftAndCarveSignal, 0.0)) *
        smoothstep(0.25, 0.65, saturate(cloudCoverage));
    const float anvilShelfProfile =
        smoothstep(0.72, 0.85, heightFraction) * (1.0 - smoothstep(0.90, 0.995, heightFraction));
    const float anvilBoost = convectiveCoreStrength * anvilShelfProfile * 0.42;

    float combinedDensity = max(baseProceduralDensity, advectedOrographicDensity) +
        0.55 * min(baseProceduralDensity, advectedOrographicDensity) + anvilBoost;
    if (advectedUpdraftAndCarveSignal < -1.0e-4) {
        const float carveAttenuation = saturate(1.0 + 1.65 * advectedUpdraftAndCarveSignal);
        combinedDensity *= carveAttenuation;
    } else if (advectedUpdraftAndCarveSignal > 1.0e-4 && combinedDensity > 0.01) {
        // Rising clear air stays invisible; positive buoyancy only lofts and thickens existing condensed cloud mass.
        const float existingCloudMask = smoothstep(0.01, 0.22, combinedDensity);
        combinedDensity += advectedUpdraftAndCarveSignal * 0.28 * existingCloudMask *
            smoothstep(0.05, 0.25, heightFraction) * (1.0 - smoothstep(0.88, 0.99, heightFraction));
    }
    return saturate(combinedDensity);
}

// Fast 1-fetch L1-cached mipmapped 3D Perlin-Worley shadow density reusing primary step mesoscale warp and envelope.
float evaluateVolumetricCloudShadowDensity3D(
    Sampler3D<half4> cloudShapeVolume, float3 shadowShearedPositionMeters, float3 shearedUpDirection, float macroField,
    float heightFraction, float cloudCoverage, float coverageThreshold, float longitudinalFootprintMeters,
    float localStepMeters, float shadowMipLevel, float3 mesoscaleWarpMeters, half mesoscaleEnvelope
) {
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const half verticalWeight = half(evaluateCloudVerticalProfile(heightFraction, macroField));
    if (verticalWeight <= half(1.0e-4h)) {
        return 0.0;
    }
    const half clampedCoverage = half(saturate(cloudCoverage));
    const half domeTaper = half(evaluateCloudDomeFieldTaper(heightFraction, macroField, float(clampedCoverage), localStepMeters));
    const half shapeWeight = half(1.0 - smoothstep(14000.0, 32000.0, longitudinalFootprintMeters));
    const half macroFieldHalf = half(macroField);
    half combinedField = macroFieldHalf;
    if (shapeWeight > half(0.005h)) {
        half4 unusedShapeSample;
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shadowShearedPositionMeters, shearedUpDirection, macroFieldHalf, half(heightFraction),
            clampedCoverage, localStepMeters, shapeWeight, min(shadowMipLevel, 6.0), mesoscaleWarpMeters,
            mesoscaleEnvelope, unusedShapeSample
        );
    }
    const half domeCombinedField = combinedField * domeTaper;
    const half coverageThresholdHalf = half(coverageThreshold);
    const half baseContrastDivisor = max(half(1.0h) - coverageThresholdHalf, half(0.12h));
    return float(saturate((domeCombinedField - coverageThresholdHalf) / baseContrastDivisor) * verticalWeight);
}
