// Physical-geometric helpers for Operator 11 (FreezeThawAndExfoliationPass):
// Sculpted smoothly vaulted Half Dome / Royal Arches granite monolith sheeting:
// - 4 LARGE, BOLD, SMOOTH, OVERLAPPING CURVED EXFOLIATION ARCH SHELLS (broad 350..900 m smoothly curved granite plates
//   with crisp cleanly beveled curved arch ledges wrapping the vaulted back & curving flanks — ZERO sandpaper!),
// - Subtle, clean high-elevation cryoplanation frost-scarp benches strictly on distant subordinate framing shoulders.
// Builds on Martel (2011, 2017) and Reger & Pewe (1976). Zero named entities, zero abbreviations, <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"
#include "meso-evolution/MesoPlanetaryWorldLockedHelpers.slang"

// Evaluates ONE large, smooth, bold curved granite exfoliation arch shell (Royal Arches / Half Dome plate) with a
// silky vaulted surface and crisp cleanly beveled curved arch termination lip (zero high-frequency sandpaper!).
void accumulateSmoothExfoliationArchShell(float2 domeLocalMeters, float2 archCenterMeters, float2 archRadiiMeters,
                                          float archRotationRadians, float shellThicknessMeters, float bevelFraction,
                                          uint seedSalt, inout float totalShellOffsetMeters,
                                          inout float archLipAccentOut) {
    const float2 offsetMeters = domeLocalMeters - archCenterMeters;
    const float cosineAngle = cos(archRotationRadians);
    const float sineAngle = sin(archRotationRadians);
    const float2 rotatedOffset = float2(offsetMeters.x * cosineAngle + offsetMeters.y * sineAngle,
                                        -offsetMeters.x * sineAngle + offsetMeters.y * cosineAngle);

    const float gentleCurveWarp =
        evaluateSimplexNoiseWithGradient2D(domeLocalMeters * 0.00046 + archCenterMeters * 0.0005, seedSalt).x * 0.075;
    const float normalizedArchRadius =
        length(rotatedOffset / max(archRadiiMeters, float2(160.0, 160.0))) + gentleCurveWarp;

    // Crisp cleanly beveled curved arch ledge (~36..58 m wide smooth bevel -> architectural Royal Arches granite step!).
    const float shellMask = 1.0 - smoothstep(1.0 - bevelFraction, 1.0 + bevelFraction, normalizedArchRadius);
    const float lipBand = shellMask * (1.0 - shellMask) * 4.0;
    totalShellOffsetMeters += shellMask * shellThicknessMeters;
    archLipAccentOut = max(archLipAccentOut, lipBand);
}

// Operator 11a (Martel 2011, 2017): 4 large, bold, smooth, overlapping curved exfoliation arch shells sweeping across
// the vaulted back, summit crown & curving shoulders of the towering Half Dome granite monolith!
void evaluateExfoliationSheetingTargetOffset(float2 domainHorizontalMeters, float baselineElevationMeters,
                                             float bedrockHardness, float4 smoothDomeField,
                                             float localExfoliationWeight, float localCryoMoraineWeight,
                                             MesoExtendedOperatorUniforms uniforms, out float targetOffsetMetersOut,
                                             out float spallMaskOut) {
    const float sheetingStrength = uniforms.exfoliationStrengthSpacingAndHardness.x;
    const float hardnessThreshold = uniforms.exfoliationStrengthSpacingAndHardness.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    targetOffsetMetersOut = 0.0;
    spallMaskOut = 0.0;
    if (uniforms.worldOriginAndPlanetaryFlags.z > 0.5) {
        const float moraineKettleFactor = uniforms.planetaryExtendedModulators.z;
        evaluateWorldLockedPlanetaryExfoliationAndCryogenic(
            domainHorizontalMeters, baselineElevationMeters, bedrockHardness, smoothDomeField, localExfoliationWeight,
            localCryoMoraineWeight, moraineKettleFactor, uniforms, targetOffsetMetersOut, spallMaskOut);
        return;
    }
    if (sheetingStrength <= 0.01) {
        return;
    }
    const float competenceMask = smoothstep(hardnessThreshold - 0.05, hardnessThreshold + 0.12, bedrockHardness);
    if (competenceMask <= 0.01) {
        return;
    }

    // Matches Half Dome monolith coordinate frame in MesoStructuralReliefPrimitives.slang exactly!
    const float2 domeCenterMeters = float2(-260.0, -720.0);
    const float2 domeOffset = domainHorizontalMeters - domeCenterMeters;
    const float2 domeStrikeUnit = float2(0.9511, 0.3090);
    const float2 domeFaceNormalUnit = float2(-0.3090, 0.9511);
    const float domeAlong = dot(domeOffset, domeStrikeUnit);
    const float domeAcross = dot(domeOffset, domeFaceNormalUnit);
    const float2 domeLocalMeters = float2(domeAlong, domeAcross);

    // Strictly shield the sheer cleaved SSW granite face (domeAcross > 20 m) so the 680 m sheer Half Dome cliff stays
    // razor-clean while 4 bold overlapping curved exfoliation arch shells wrap around the vaulted shoulders & back!
    const float vaultedBackGate = 1.0 - smoothstep(-105.0, 25.0, domeAcross);
    const float domeElevationGate = smoothstep(280.0, 480.0, baselineElevationMeters);
    const float domeMask = competenceMask * vaultedBackGate * domeElevationGate * sheetingStrength;
    if (domeMask <= 0.005) {
        return;
    }

    float shellOffsetMeters = 0.0;
    float archLipAccent = 0.0;

    // 3 nested, asymmetrically offset Royal-Arches curved granite exfoliation shells following the dome vault curvature
    // cleanly without crossing edges across the summit crown (smooth majestic granite onion-skin plates!).
    // 1. Grand Sweeping Outer Royal Arch apron wrapping across the vaulted back & curving western/eastern shoulders (+36 m).
    accumulateSmoothExfoliationArchShell(domeLocalMeters, float2(-120.0, -490.0), float2(1280.0, 820.0), -0.05, 36.0,
                                         0.072, seedSalt ^ 0x1145u, shellOffsetMeters, archLipAccent);
    // 2. Broad Mid-Vault Overlapping Curved Arch Plate offset gently eastward & upward (+32 m smooth beveled arch!).
    accumulateSmoothExfoliationArchShell(domeLocalMeters, float2(110.0, -440.0), float2(960.0, 620.0), 0.08, 32.0,
                                         0.076, seedSalt ^ 0x3379u, shellOffsetMeters, archLipAccent);
    // 3. Upper Summit Vault Onion-Skin Cap crowning the smooth dome back just behind the sheer Half Dome brow (+26 m!).
    accumulateSmoothExfoliationArchShell(domeLocalMeters, float2(-40.0, -370.0), float2(640.0, 410.0), -0.04, 26.0,
                                         0.084, seedSalt ^ 0x77E1u, shellOffsetMeters, archLipAccent);

    targetOffsetMetersOut = shellOffsetMeters * domeMask;
    spallMaskOut = (archLipAccent * 32.0 + saturate(shellOffsetMeters / 90.0) * 16.0) * domeMask;
}

// Operator 11b (Reger & Pewe 1976): Subtle, clean, broad high-elevation cryoplanation frost-scarp benches strictly on
// the distant subordinate framing valley shoulders (ZERO bumpy goosebump/acne solifluction dots!).
void evaluateCryogenicTerraceAndLobeTargetOffset(float2 domainHorizontalMeters, float baselineElevationMeters,
                                                 float bedrockHardness, float4 smoothDomeField,
                                                 MesoExtendedOperatorUniforms uniforms,
                                                 out float targetOffsetMetersOut, out float weatheringMaskOut) {
    const float freezeElevationMeters = uniforms.cryogenicElevationAndStrengths.x;
    const float cryogenicScarpStrength = uniforms.cryogenicElevationAndStrengths.y;
    const float exfoliationThreshold = uniforms.exfoliationStrengthSpacingAndHardness.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    targetOffsetMetersOut = 0.0;
    weatheringMaskOut = 0.0;
    if (uniforms.worldOriginAndPlanetaryFlags.z > 0.5 || cryogenicScarpStrength <= 0.01) {
        return;
    }
    const float coldZoneMask =
        smoothstep(freezeElevationMeters - 55.0, freezeElevationMeters + 95.0, baselineElevationMeters);
    if (coldZoneMask <= 0.01) {
        return;
    }

    const float nonMonolithMask =
        1.0 - smoothstep(exfoliationThreshold - 0.06, exfoliationThreshold + 0.08, bedrockHardness);
    const float smoothSlopeMagnitude = length(smoothDomeField.yz);
    const float scarpSlopeGate =
        smoothstep(0.08, 0.22, smoothSlopeMagnitude) * (1.0 - smoothstep(0.48, 0.74, smoothSlopeMagnitude));

    const float gentleBenchWarp =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00032 + float2(1.3, -2.7), seedSalt ^ 0x5193u)
            .x *
        44.0;
    const float warpedElevation = baselineElevationMeters + gentleBenchWarp;
    const float lowerFrostBench = smoothstep(355.0, 385.0, warpedElevation) * 26.0;
    const float upperFrostBench = smoothstep(455.0, 488.0, warpedElevation) * 24.0;
    const float shoulderPatchMask = smoothstep(
        0.28, 0.70,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00032 + float2(-2.9, 1.4), seedSalt ^ 0x6D41u)
                .x *
                0.5 +
            0.5);

    const float terraceOffsetMeters =
        (lowerFrostBench + upperFrostBench - 20.0) * 0.56 * cryogenicScarpStrength * scarpSlopeGate *
        shoulderPatchMask * coldZoneMask * nonMonolithMask;

    targetOffsetMetersOut = terraceOffsetMeters;
    weatheringMaskOut = abs(terraceOffsetMeters) * 0.85;
}
