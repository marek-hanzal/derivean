// Cohesive hardware-mipmapped 3D Perlin-Worley volumetric cloud shape and Worley cauliflower erosion density sampling
// (254 lines) with incommensurate oblique-rotated 113 km mesoscale domain warp + weather-bank envelope and zero-fetch
// reuse across primary rays, light-march taps, and Beer shadow map cascades.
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
    // Temperate broken skies favor bold Perlin-Worley cauliflower domes modulated gently by the 113 km mesoscale
    // weather-bank envelope (mean 1.00, fading smoothly by coverage 0.74 so dense stratocumulus decks never open
    // artificial gaps); D6 overcast (0.84..0.95) develops undulating 3D storm rolls while 100% opaque overcast
    // (0.955..1.0) closes residual solar-disc pinholes cleanly.
    const half cumulusCharacter = half(0.72h) * shapeSample.r + half(0.20h) * shapeSample.b + half(0.08h) * shapeSample.g;
    const half stratiformCharacter = half(0.42h) * shapeSample.r + half(0.36h) * shapeSample.b + half(0.22h) * shapeSample.g;
    const half baseCharacter = lerp(cumulusCharacter, stratiformCharacter, smoothstep(half(0.68h), half(0.95h), clampedCoverage));
    const half bankModulation = lerp(
        half(0.80h) + half(0.40h) * mesoscaleEnvelope,
        half(0.88h) + half(0.24h) * mesoscaleEnvelope,
        smoothstep(half(0.55h), half(0.88h), clampedCoverage)
    );
    const half modulatedCumulus = saturate(baseCharacter * bankModulation);
    const half turbulentOvercast = half(0.24h) + half(0.76h) * modulatedCumulus;
    const half opaqueSeal = half(0.78h) + half(0.22h) * baseCharacter;
    const half brokenToStorm = lerp(modulatedCumulus, turbulentOvercast, smoothstep(half(0.80h), half(0.94h), clampedCoverage));
    return lerp(brokenToStorm, opaqueSeal, smoothstep(half(0.955h), half(1.0h), clampedCoverage));
}

half sampleVolumetricCloudMacroShapeField(
    Sampler3D<half4> cloudShapeVolume, float3 shearedPositionMeters, float3 shearedUpDirection, half macroField,
    half heightFraction, half clampedCoverage, float localStepMeters, half shapeWeight, float shapeMipLevel,
    float3 mesoscaleWarpMeters, half mesoscaleEnvelope, out half4 shapeSampleOut
) {
    const float verticalStackScale = 0.18 * (1.0 - smoothstep(180.0, 420.0, localStepMeters));
    const float3 shapeSampleCoordinates =
        mul(cloudShapeRotationMatrix, shearedPositionMeters + mesoscaleWarpMeters) *
            volumetricCloudShapeInverseRepeatPerMeter +
        shearedUpDirection * (float(heightFraction) * verticalStackScale) + float3(0.08, 0.42, 0.16);
    shapeSampleOut = cloudShapeVolume.SampleLevel(shapeSampleCoordinates, shapeMipLevel);
    const half shapeCharacter =
        evaluateVolumetricCloudShapeCharacter(shapeSampleOut, clampedCoverage, mesoscaleEnvelope);
    const half macroBlendWeight = lerp(half(0.48h), half(0.60h), smoothstep(half(0.64h), half(0.80h), clampedCoverage));
    return lerp(macroField, macroBlendWeight * macroField + (half(1.0h) - macroBlendWeight) * shapeCharacter, shapeWeight);
}

// Samples the 1-fetch L1-cached 113 km mesoscale domain warp and weather-bank envelope shared identically by sky
// raymarching, terrain foreground clouds, and Beer Volumetric Shadow Map baking so shadows match cloud shapes 1:1.
void sampleVolumetricCloudMesoscaleField(
    Sampler3D<half4> cloudShapeVolume, float3 shearedPositionMeters, float footprintMeters, half clampedCoverage,
    out float3 mesoscaleWarpMetersOut, out half mesoscaleEnvelopeOut
) {
    const float mesoscaleMipLevel =
        clamp(log2(max(footprintMeters / volumetricCloudMesoscaleTexelMeters, 1.0)) + 0.85, 0.85, 2.5);
    const float3 mesoscaleSampleCoordinates =
        mul(cloudMesoscaleRotationMatrix, shearedPositionMeters) * volumetricCloudMesoscaleInverseRepeatPerMeter +
        float3(0.31, 0.17, 0.59);
    const half4 mesoscaleSample = cloudShapeVolume.SampleLevel(mesoscaleSampleCoordinates, mesoscaleMipLevel);
    mesoscaleWarpMetersOut = (float3(mesoscaleSample.g, mesoscaleSample.a, mesoscaleSample.b) - 0.5) * 9500.0;
    mesoscaleEnvelopeOut = lerp(
        half(0.55h) * mesoscaleSample.g + half(0.45h) * mesoscaleSample.a,
        half(1.0h),
        smoothstep(half(0.86h), half(1.0h), clampedCoverage)
    );
}

// Evaluates 3D volumetric cloud density from hardware-mipmapped tileable 64^3 Perlin-Worley shape (37 km oblique
// repeat warped by a 113 km oblique mesoscale bank) and 64^3 dual-band Worley cauliflower detail (2.05 km oblique
// repeat) with exact clear-sky early-out, organic undulating bases, dome-tapered crowns, step-Nyquist hardware LOD,
// strictly monotonic Schneider & Vos (2015) / Nubis edge erosion, and exported state for zero-fetch shadow probes.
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
    const half clampedCoverage = half(saturate(cloudCoverage));
    const half domeTaper = half(evaluateCloudDomeFieldTaper(heightFraction, macroField, float(clampedCoverage), localStepMeters));
    const float longitudinalFootprintMeters = max(pixelFootprintMeters, localStepMeters * 0.72);
    const half shapeWeight = half(1.0 - smoothstep(16000.0, 42000.0, longitudinalFootprintMeters));
    const half macroFieldHalf = half(macroField);
    const half coverageThresholdHalf = half(coverageThreshold);
    // Exact upper bound (shapeCharacter <= 1.0) skips 3D texture fetches across guaranteed clear air.
    const half macroBlendWeight = lerp(half(0.48h), half(0.60h), smoothstep(half(0.64h), half(0.80h), clampedCoverage));
    const half maximumPossibleField =
        lerp(macroFieldHalf, macroBlendWeight * macroFieldHalf + (half(1.0h) - macroBlendWeight), shapeWeight) * domeTaper;
    if (maximumPossibleField <= coverageThresholdHalf) {
        return 0.0;
    }

    half combinedField = macroFieldHalf;
    half baseUndulation = half(0.0h);
    if (shapeWeight > half(0.005h)) {
        const float shapeFootprintMeters = max(pixelFootprintMeters * 1.30, localStepMeters * 0.68);
        const float shapeMipLevelFloat =
            clamp(log2(max(shapeFootprintMeters / volumetricCloudShapeTexelMeters, 1.0)) + 0.10, 0.0, 4.2);
        stepStateOut.shapeMipLevel = half(shapeMipLevelFloat);
        sampleVolumetricCloudMesoscaleField(
            cloudShapeVolume, shearedPositionMeters, shapeFootprintMeters, clampedCoverage,
            stepStateOut.mesoscaleWarpMeters, stepStateOut.mesoscaleEnvelope
        );

        half4 shapeSample = half4(0.5h, 0.5h, 0.5h, 0.5h);
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shearedPositionMeters, shearedUpDirection, macroFieldHalf, half(heightFraction),
            clampedCoverage, localStepMeters, shapeWeight, shapeMipLevelFloat, stepStateOut.mesoscaleWarpMeters,
            stepStateOut.mesoscaleEnvelope, shapeSample
        );
        stepStateOut.detailWarpMeters = (float3(shapeSample.gab) - 0.5) * 950.0;
        baseUndulation = (shapeSample.b - half(0.5h)) * half(2.0h) * shapeWeight *
            half(1.0 - smoothstep(240.0, 560.0, localStepMeters)) *
            (half(1.0h) - smoothstep(half(0.92h), half(0.98h), clampedCoverage));
    }

    const half verticalWeight =
        half(evaluateCloudVerticalProfile(heightFraction, float(combinedField), float(baseUndulation)));
    if (verticalWeight <= half(1.0e-4h)) {
        return 0.0;
    }
    const half domeCombinedField = combinedField * domeTaper;
    const half baseContrastDivisor = max(half(1.0h) - coverageThresholdHalf, half(0.14h));
    half density = saturate((domeCombinedField - coverageThresholdHalf) / baseContrastDivisor) * verticalWeight;
    if (density <= half(1.0e-4h)) {
        return 0.0;
    }

    // Gate Worley detail erosion cleanly by physical angular pixel footprint and Nyquist step spacing so near/mid
    // clouds keep sharp cauliflower florets while grazing horizon rays smoothly band-limit without aliasing breakup.
    const half detailRangeWeight = half(1.0 - smoothstep(50.0, 165.0, pixelFootprintMeters)) *
        half(1.0 - smoothstep(210.0, 490.0, localStepMeters));
    if (includeMicroDetail && detailRangeWeight > half(0.01h)) {
        const half heavyOvercastDetailAllowance =
            lerp(half(1.0h), half(0.68h), smoothstep(half(0.76h), half(0.94h), clampedCoverage));
        const half overcastDetailAllowance =
            heavyOvercastDetailAllowance * (half(1.0h) - smoothstep(half(0.955h), half(1.0h), clampedCoverage));
        stepStateOut.detailWeight = detailRangeWeight * overcastDetailAllowance;
        const float detailFootprintMeters = max(pixelFootprintMeters * 1.55, localStepMeters * 0.40);
        const float detailMipLevelFloat =
            clamp(log2(max(detailFootprintMeters / volumetricCloudDetailTexelMeters, 1.0)) + 0.28, 0.0, 5.4);
        stepStateOut.detailMipLevel = half(detailMipLevelFloat);
        const float3 detailSampleCoordinates =
            mul(cloudDetailRotationMatrix, shearedPositionMeters + stepStateOut.detailWarpMeters) *
            volumetricCloudDetailInverseRepeatPerMeter;
        const half4 detailSample = cloudDetailVolume.SampleLevel(detailSampleCoordinates, detailMipLevelFloat);
        // Combine primary (4/8/16) and fine (6/12/24) Worley cauliflower florets with base wispy turbulence.
        const half primaryCauliflower = half(0.66h) * detailSample.r + half(0.24h) * detailSample.g + half(0.10h) * detailSample.b;
        const half overcastRoll = half(0.56h) * detailSample.a + half(0.28h) * detailSample.r + half(0.16h) * detailSample.b;
        const half detailBillow = lerp(primaryCauliflower, overcastRoll, smoothstep(half(0.78h), half(0.94h), clampedCoverage));
        stepStateOut.detailBillow = detailBillow;

        // Strictly monotonic Schneider & Vos (2015) / Horizon Nubis remap carving (zero detached halo rings):
        // cloud bases curl into wispy tendrils while flanks and crowns carve into crisp billowing cauliflower domes.
        const half heightModifier =
            lerp(half(1.0h) - detailSample.b * half(0.42h), detailBillow, saturate(half(heightFraction) * half(2.7h)));
        const half erosionStrength = lerp(half(0.46h), half(0.26h), clampedCoverage) * stepStateOut.detailWeight;
        const half erosionAmount = (half(1.0h) - heightModifier) * erosionStrength;
        density = saturate((density - erosionAmount) / max(half(1.0h) - erosionAmount, half(0.24h)));
        // Gentle condensation shoulder turns eroded cumulus borders into crisp sculpted billows without aliasing spikes.
        const half condensationCrispness = lerp(half(1.10h), half(1.0h), smoothstep(half(0.75h), half(0.94h), clampedCoverage));
        density = saturate(density * condensationCrispness);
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
        smoothstep(0.72, 0.94, macroField + 0.34 * max(advectedUpdraftAndCarveSignal, 0.0)) *
        smoothstep(0.25, 0.65, saturate(cloudCoverage));
    const float anvilShelfProfile =
        smoothstep(0.72, 0.85, heightFraction) * (1.0 - smoothstep(0.90, 0.995, heightFraction));
    const float anvilBoost = convectiveCoreStrength * anvilShelfProfile * 0.38;

    float combinedDensity = max(baseProceduralDensity, advectedOrographicDensity) +
        0.55 * min(baseProceduralDensity, advectedOrographicDensity) + anvilBoost;
    if (advectedUpdraftAndCarveSignal < -1.0e-4) {
        const float carveAttenuation = saturate(1.0 + 2.2 * advectedUpdraftAndCarveSignal);
        combinedDensity *= carveAttenuation;
    } else if (advectedUpdraftAndCarveSignal > 1.0e-4 && combinedDensity > 0.01) {
        // Rising clear air stays invisible; positive buoyancy only lofts and thickens existing condensed cloud mass.
        const float existingCloudMask = smoothstep(0.01, 0.22, combinedDensity);
        combinedDensity += advectedUpdraftAndCarveSignal * 0.28 * existingCloudMask *
            smoothstep(0.05, 0.25, heightFraction) * (1.0 - smoothstep(0.88, 0.99, heightFraction));
    }
    return saturate(combinedDensity);
}

// Fast 1-fetch L1-cached mipmapped 3D Perlin-Worley shadow density matching the primary 72/28 shape balance and
// reusing primary step mesoscale warp and envelope.
float evaluateVolumetricCloudShadowDensity3D(
    Sampler3D<half4> cloudShapeVolume, float3 shadowShearedPositionMeters, float3 shearedUpDirection, float macroField,
    float heightFraction, float cloudCoverage, float coverageThreshold, float longitudinalFootprintMeters,
    float localStepMeters, float shadowMipLevel, float3 mesoscaleWarpMeters, half mesoscaleEnvelope
) {
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const half clampedCoverage = half(saturate(cloudCoverage));
    const half domeTaper = half(evaluateCloudDomeFieldTaper(heightFraction, macroField, float(clampedCoverage), localStepMeters));
    const half shapeWeight = half(1.0 - smoothstep(16000.0, 42000.0, longitudinalFootprintMeters));
    const half macroFieldHalf = half(macroField);
    half combinedField = macroFieldHalf;
    half baseUndulation = half(0.0h);
    if (shapeWeight > half(0.005h)) {
        half4 shadowShapeSample;
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shadowShearedPositionMeters, shearedUpDirection, macroFieldHalf, half(heightFraction),
            clampedCoverage, localStepMeters, shapeWeight, min(shadowMipLevel, 5.0), mesoscaleWarpMeters,
            mesoscaleEnvelope, shadowShapeSample
        );
        baseUndulation = (shadowShapeSample.b - half(0.5h)) * half(2.0h) * shapeWeight *
            half(1.0 - smoothstep(240.0, 560.0, localStepMeters));
    }
    const half verticalWeight =
        half(evaluateCloudVerticalProfile(heightFraction, float(combinedField), float(baseUndulation)));
    if (verticalWeight <= half(1.0e-4h)) {
        return 0.0;
    }
    const half domeCombinedField = combinedField * domeTaper;
    const half coverageThresholdHalf = half(coverageThreshold);
    const half baseContrastDivisor = max(half(1.0h) - coverageThresholdHalf, half(0.14h));
    return float(saturate((domeCombinedField - coverageThresholdHalf) / baseContrastDivisor) * verticalWeight);
}
