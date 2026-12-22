// Hardware-mipmapped 3D Perlin-Worley volumetric cloud shape and Worley cauliflower erosion density sampling.
// References: Perlin (2002); Worley (1996); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "world/CloudMacroFieldCommon.slang"

float evaluateVolumetricCloudShapeCharacter(float4 shapeSample, float cloudCoverage) {
    // Temperate skies favor billowy Perlin-Worley cauliflower domes blended with cellular cumulus banks; dense
    // overcast transitions smoothly toward closed stratiform decks (eliminating solar pinholes at 100% overcast).
    const float clampedCoverage = saturate(cloudCoverage);
    const float cumulusCharacter = 0.68 * shapeSample.r + 0.22 * shapeSample.b + 0.10 * shapeSample.g;
    const float stratiformCharacter = 0.55 * shapeSample.b + 0.45 * shapeSample.g;
    const float blendedCharacter = lerp(cumulusCharacter, stratiformCharacter, smoothstep(0.68, 0.98, clampedCoverage));
    return lerp(blendedCharacter, 0.72 + 0.28 * blendedCharacter, smoothstep(0.88, 1.0, clampedCoverage));
}

float sampleVolumetricCloudMacroShapeField(
    Sampler3D cloudShapeVolume, float3 shearedPositionMeters, float3 shearedUpDirection, float macroField,
    float heightFraction, float clampedCoverage, float localStepMeters, float shapeWeight, float shapeMipLevel
) {
    // Gentle macro-streamline domain warp breaks up periodic tiling along the horizon at zero texture-fetch cost.
    const float3 macroWarpMeters = float3(macroField - 0.5, 0.0, 0.5 - macroField) * 5500.0;
    const float verticalStackScale = 0.16 * (1.0 - smoothstep(180.0, 420.0, localStepMeters));
    const float3 shapeSampleCoordinates =
        (shearedPositionMeters + macroWarpMeters) * volumetricCloudShapeInverseRepeatPerMeter +
        shearedUpDirection * (heightFraction * verticalStackScale) + float3(0.08, 0.42, 0.16);
    const float4 shapeSample = cloudShapeVolume.SampleLevel(shapeSampleCoordinates, shapeMipLevel);
    const float shapeCharacter = evaluateVolumetricCloudShapeCharacter(shapeSample, clampedCoverage);
    return lerp(macroField, 0.60 * macroField + 0.40 * shapeCharacter, shapeWeight);
}

// Evaluates 3D volumetric cloud density from hardware-mipmapped tileable 64^3 Perlin-Worley shape (30 km repeat,
// macro-warped to break horizon tiling) and 64^3 Worley fractal cauliflower detail (3.2 km repeat) volumes with exact
// clear-sky early-out, dome-tapered cumulus crowns, step-Nyquist hardware LOD filtering, monotonic Schneider-Vos
// (2015) erosion, and exported detail billow state for directional 3D cauliflower surface self-shadowing.
float evaluateVolumetricCloudDensity3D(
    Sampler3D cloudShapeVolume, Sampler3D cloudDetailVolume,
    float3 shearedPositionMeters, float3 shearedUpDirection, float macroField, float heightFraction,
    float cloudCoverage, float coverageThreshold, float pixelFootprintMeters, float localStepMeters,
    bool includeMicroDetail, out float shapeMipLevelOut, out float detailMipLevelOut,
    out float detailWeightOut, out float detailBillowOut
) {
    shapeMipLevelOut = 0.0;
    detailMipLevelOut = 0.0;
    detailWeightOut = 0.0;
    detailBillowOut = 0.5;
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
    // Exact upper bound (shapeCharacter <= 1.0) skips 3D texture fetches across clear air.
    const float maximumPossibleField = lerp(macroField, 0.60 * macroField + 0.40, shapeWeight) * domeTaper;
    if (maximumPossibleField <= coverageThreshold) {
        return 0.0;
    }

    float combinedField = macroField;
    if (shapeWeight > 0.005) {
        // Strictly monotonic step-Nyquist hardware LOD smooths 15..70 km grazing horizon decks (zero vertical slicing)
        // while capping cleanly at MIP 3.85 (4^3-8^3 lattice2 mesoscale bands) so 185+ km limb decks never wash out to
        // flat MIP 5-6 gray.
        const float shapeFootprintMeters = max(pixelFootprintMeters * 1.35, localStepMeters * 0.96);
        shapeMipLevelOut =
            clamp(log2(max(shapeFootprintMeters / volumetricCloudShapeTexelMeters, 1.0)) + 0.40, 0.0, 3.85);
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shearedPositionMeters, shearedUpDirection, macroField, heightFraction, clampedCoverage,
            localStepMeters, shapeWeight, shapeMipLevelOut
        );
    }

    const float domeCombinedField = combinedField * domeTaper;
    const float baseContrastDivisor = max(1.0 - coverageThreshold, 0.12);
    float density = saturate((domeCombinedField - coverageThreshold) / baseContrastDivisor) * verticalWeight;
    const float cumulusDetailAllowance = 1.0 - smoothstep(0.75, 0.95, clampedCoverage);
    if (includeMicroDetail && density > 0.0 && cumulusDetailAllowance > 0.01 && localStepMeters < 560.0) {
        // Crisp MIP 0-1 64^3 Worley cauliflower florets on overhead & close/mid cumulus (localStep < 560 m), tapering
        // cleanly before grazing horizon decks so far clouds stay silky-smooth and overcast steam skips detail fetches.
        detailWeightOut = cumulusDetailAllowance * (1.0 - smoothstep(200.0, 560.0, localStepMeters));
        const float detailFootprintMeters = max(pixelFootprintMeters * 2.0, localStepMeters * 0.28);
        detailMipLevelOut =
            clamp(log2(max(detailFootprintMeters / volumetricCloudDetailTexelMeters, 1.0)), 0.0, 6.0);
        const float3 detailSample = cloudDetailVolume.SampleLevel(
            shearedPositionMeters * volumetricCloudDetailInverseRepeatPerMeter, detailMipLevelOut
        ).rgb;
        // Bounded-derivative strictly monotonic Schneider-Vos cauliflower carving (zero halo rings).
        detailBillowOut = lerp(detailSample.r, 0.78 * detailSample.r + 0.22 * detailSample.b, 0.20);
        const float erosionStrength = lerp(0.66, 0.18, clampedCoverage) * detailWeightOut;
        const float heightErosionWeight = lerp(0.62, 1.0, heightFraction);
        const float erosion = (1.0 - detailBillowOut) * erosionStrength * heightErosionWeight;
        density = saturate(density - erosion * (0.45 + 0.55 * density));
    }
    return density;
}

// Fast 1-fetch L1-cached mipmapped 3D Perlin-Worley shadow density along the Sun/Moon light-march ray.
float evaluateVolumetricCloudShadowDensity3D(
    Sampler3D cloudShapeVolume, float3 shadowShearedPositionMeters, float3 shearedUpDirection, float macroField,
    float heightFraction, float cloudCoverage, float coverageThreshold, float longitudinalFootprintMeters,
    float localStepMeters, float shadowMipLevel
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
        combinedField = sampleVolumetricCloudMacroShapeField(
            cloudShapeVolume, shadowShearedPositionMeters, shearedUpDirection, macroField, heightFraction,
            clampedCoverage, localStepMeters, shapeWeight, min(shadowMipLevel, 6.0)
        );
    }
    const float domeCombinedField = combinedField * domeTaper;
    const float baseContrastDivisor = max(1.0 - coverageThreshold, 0.12);
    return saturate((domeCombinedField - coverageThreshold) / baseContrastDivisor) * verticalWeight;
}
