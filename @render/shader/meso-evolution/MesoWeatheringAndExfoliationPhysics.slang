// Physical-geometric helpers for Operator 11 (FreezeThawAndExfoliationPass):
// ZERO periodic frac()/sin() contour rings! Evaluated strictly from C2-smooth baseline elevation:
// - 3 independent non-concentric, irregular, jagged-edged granite exfoliation slab sheets intersected by oblique
//   tectonic joint cracks & blocky facets on high-competence monolith domes (Martel 2011, 2017 — Half Dome / Yosemite),
// - Non-periodic frost-shattered angular cryoplanation tor benches above freeze elevation (Reger & Pewe 1976; Nelson 1998),
// - Irregular staggered downslope-convex solifluction tongue lobes on coherent cold mid-slopes (Matsuoka 2001).
// Strictly physical-geometric mechanisms, zero named geological entities, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Evaluates one single non-periodic domain-warped granite exfoliation plate with a jagged fractured rock termination.
float evaluateSingleIrregularExfoliationPlate(float2 domainHorizontalMeters, float baselineElevationMeters,
                                              float plateWavelengthMeters, float elevationWeight, float threshold,
                                              uint seedSalt) {
    const float inverseScale = 1.0 / max(plateWavelengthMeters, 180.0);
    // Multi-scale blocky fracture warp makes slab termination edges jagged & rocky, never smooth mathematical ellipses!
    const float2 fineRockWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * (inverseScale * 4.2) + float2(1.7, -2.3), 3u,
                                      seedSalt ^ 0x31A9u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * (inverseScale * 4.2) + float2(-2.9, 1.4), 3u,
                                      seedSalt ^ 0x62C7u)) *
                                (plateWavelengthMeters * 0.16);
    const float2 macroWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * (inverseScale * 0.85) + float2(2.3, -1.9),
                                           seedSalt ^ 0x19E3u)
            .x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * (inverseScale * 0.85) + float2(-1.4, 3.1),
                                           seedSalt ^ 0x84B1u)
            .x) *
                             (plateWavelengthMeters * 0.28);
    const float2 warpedHorizontal = domainHorizontalMeters + macroWarp + fineRockWarp;
    const float elevationBias = (baselineElevationMeters - 620.0) * elevationWeight * inverseScale;
    const float rawSlabField =
        evaluateSimplexNoiseWithGradient2D(warpedHorizontal * inverseScale + float2(elevationBias, -elevationBias * 0.65),
                                           seedSalt ^ 0xA53Du)
            .x *
            0.5 +
        0.5;
    // Crisp beveled single rock-step edge (zero periodic wrap, zero 1-pixel dotted seams!).
    return smoothstep(threshold - 0.11, threshold + 0.11, rawSlabField);
}

// Operator 11a (Martel 2011): 3 irregular non-concentric overlapping granite exfoliation plates + oblique joint cracks.
void evaluateExfoliationSheetingTargetOffset(float2 domainHorizontalMeters, float baselineElevationMeters,
                                             float bedrockHardness, float4 smoothDomeField,
                                             MesoExtendedOperatorUniforms uniforms, out float targetOffsetMetersOut,
                                             out float spallMaskOut) {
    const float sheetingStrength = uniforms.exfoliationStrengthSpacingAndHardness.x;
    const float shellSpacingMeters = max(uniforms.exfoliationStrengthSpacingAndHardness.y, 40.0);
    const float hardnessThreshold = uniforms.exfoliationStrengthSpacingAndHardness.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    targetOffsetMetersOut = 0.0;
    spallMaskOut = 0.0;
    if (sheetingStrength <= 0.01) {
        return;
    }
    const float competenceMask = smoothstep(hardnessThreshold - 0.06, hardnessThreshold + 0.12, bedrockHardness);
    if (competenceMask <= 0.01) {
        return;
    }

    const float2 smoothGradient = smoothDomeField.yz;
    const float smoothSlopeMagnitude = length(smoothGradient);
    const float domeEnvelopeMask =
        smoothstep(290.0, 480.0, baselineElevationMeters) *
        saturate(smoothstep(-0.008, 0.014, smoothDomeField.w) * 0.72 + smoothstep(0.12, 0.58, smoothSlopeMagnitude) * 0.94);

    // 3 completely independent, non-concentric irregular granite exfoliation plates of different scales & thicknesses:
    const float scaleBaseMeters = shellSpacingMeters * 9.5;
    const float plateOuter = evaluateSingleIrregularExfoliationPlate(
        domainHorizontalMeters + float2(420.0, -290.0), baselineElevationMeters, scaleBaseMeters * 1.15, 0.55, 0.52,
        seedSalt ^ 0x1145u);
    const float plateMiddle = evaluateSingleIrregularExfoliationPlate(
        domainHorizontalMeters + float2(-680.0, 510.0), baselineElevationMeters, scaleBaseMeters * 0.78, 0.42, 0.46,
        seedSalt ^ 0x3379u);
    const float plateUpper = evaluateSingleIrregularExfoliationPlate(
        domainHorizontalMeters + float2(190.0, 740.0), baselineElevationMeters, scaleBaseMeters * 0.54, 0.35, 0.55,
        seedSalt ^ 0x55B3u);

    // Edge-spall scar accent along each irregular slab breakline.
    const float plateEdgeAccent =
        saturate(plateOuter * (1.0 - plateOuter) * 4.0 + plateMiddle * (1.0 - plateMiddle) * 4.0 +
                 plateUpper * (1.0 - plateUpper) * 4.0);
    const float slabThicknessMeters =
        (plateOuter - 0.42) * 42.0 + (plateMiddle - 0.46) * 28.0 + (plateUpper - 0.50) * 19.0 -
        plateEdgeAccent * 6.5 * smoothstep(0.18, 0.65, smoothSlopeMagnitude);

    // Conjugate steep oblique granite joint cracks & dihedral rock gullies slicing across the monolith & shoulders!
    const float2 jointWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0014 + float2(1.2, -2.8), 2u, seedSalt ^ 0x71E1u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0014 + float2(-2.4, 1.7), 2u, seedSalt ^ 0x92D3u)) *
                             95.0;
    const float2 jointPoint = domainHorizontalMeters + jointWarp;
    const float2 jointAxisA = float2(jointPoint.x * 0.84 + jointPoint.y * 0.54, -jointPoint.x * 0.54 + jointPoint.y * 0.84);
    const float2 jointAxisB = float2(jointPoint.x * 0.32 - jointPoint.y * 0.95, jointPoint.x * 0.95 + jointPoint.y * 0.32);
    const float jointSignalA =
        evaluateSimplexNoiseWithGradient2D(float2(jointAxisA.x * 0.00055, jointAxisA.y * 0.0024), seedSalt ^ 0xC419u).x;
    const float jointSignalB =
        evaluateSimplexNoiseWithGradient2D(float2(jointAxisB.x * 0.00062, jointAxisB.y * 0.0028), seedSalt ^ 0xE837u).x;
    const float crackA = exp(-pow(abs(jointSignalA) / 0.085, 1.8));
    const float crackB = exp(-pow(abs(jointSignalB) / 0.075, 1.8)) * 0.72;
    const float jointChasmMeters =
        max(crackA, crackB) * 24.0 * smoothstep(0.24, 0.78, smoothSlopeMagnitude);

    // Broad blocky granite crag facets breaking any remaining synthetic smoothness on summit & cliff brow.
    const float3 cragFacets = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.0011, 3u, 2.05, 0.48, 0.24, 0.62, 0.28, 0.40, seedSalt ^ 0xF321u);
    const float blockyCragMeters = (cragFacets.x - 0.46) * 24.0 * smoothstep(0.14, 0.62, smoothSlopeMagnitude);

    const float combinedMask = competenceMask * domeEnvelopeMask * sheetingStrength;
    targetOffsetMetersOut = (slabThicknessMeters - jointChasmMeters + blockyCragMeters) * combinedMask;
    spallMaskOut = (plateEdgeAccent * 18.0 + max(crackA, crackB) * 22.0) * combinedMask;
}

// Irregular staggered 3x3 lattice of downslope-bulging periglacial solifluction garland lobes (zero horizontal bands!).
float evaluateStaggeredSolifluctionLobesMeters(float2 domainHorizontalMeters, float2 downslopeUnit,
                                               float cellSizeMeters, uint seedSalt) {
    const float2 contourUnit = float2(-downslopeUnit.y, downslopeUnit.x);
    const float2 slopeSpaceMeters =
        float2(dot(domainHorizontalMeters, contourUnit), dot(domainHorizontalMeters, downslopeUnit));
    const float safeCellMeters = max(cellSizeMeters, 160.0);
    const float2 gridCoordinate = slopeSpaceMeters / safeCellMeters;
    const int2 baseCell = int2(floor(gridCoordinate));
    float maximumLobeMeters = 0.0;

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int2 cellIndex = baseCell + int2(offsetX, offsetY);
            if (hashLatticeCellUnit(cellIndex, seedSalt ^ 0x4A21u) < 0.28) {
                continue;
            }
            const float2 jitter = hashLatticeCellUnitPair(cellIndex, seedSalt ^ 0x8F17u);
            const float2 centerMeters = (float2(cellIndex) + float2(0.18, 0.18) + jitter * 0.64) * safeCellMeters;
            const float2 localOffset = slopeSpaceMeters - centerMeters;
            const float widthScale = lerp(0.72, 1.18, hashLatticeCellUnit(cellIndex, seedSalt ^ 0xB39Du));
            const float normalizedAcross = localOffset.x / max(safeCellMeters * 0.44 * widthScale, 48.0);
            const float acrossSquared = normalizedAcross * normalizedAcross;
            if (acrossSquared >= 1.02) {
                continue;
            }
            const float tongueAdvance = (1.0 - acrossSquared) * safeCellMeters * 0.34;
            const float normalizedAlong = (localOffset.y - tongueAdvance) / max(safeCellMeters * 0.48, 48.0);
            if (normalizedAlong < -0.92 || normalizedAlong > 0.26) {
                continue;
            }
            const float backTread = smoothstep(-0.88, -0.18, normalizedAlong);
            const float frontBank = 1.0 - smoothstep(-0.02, 0.24, normalizedAlong);
            const float lateralArch = pow(saturate(1.0 - acrossSquared), 0.80);
            maximumLobeMeters = max(maximumLobeMeters, backTread * frontBank * lateralArch * 15.0);
        }
    }
    return maximumLobeMeters;
}

// Operator 11b (Nelson 1998; Matsuoka 2001): Non-periodic frost-riven cryoplanation tor benches & solifluction lobes.
void evaluateCryogenicTerraceAndLobeTargetOffset(float2 domainHorizontalMeters, float baselineElevationMeters,
                                                 float bedrockHardness, float4 smoothDomeField,
                                                 MesoExtendedOperatorUniforms uniforms,
                                                 out float targetOffsetMetersOut, out float weatheringMaskOut) {
    const float freezeElevationMeters = uniforms.cryogenicElevationAndStrengths.x;
    const float cryogenicScarpStrength = uniforms.cryogenicElevationAndStrengths.y;
    const float solifluctionLobeStrength = uniforms.cryogenicElevationAndStrengths.z;
    const float exfoliationThreshold = uniforms.exfoliationStrengthSpacingAndHardness.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    targetOffsetMetersOut = 0.0;
    weatheringMaskOut = 0.0;
    const float coldZoneMask =
        smoothstep(freezeElevationMeters - 65.0, freezeElevationMeters + 115.0, baselineElevationMeters);
    if (coldZoneMask <= 0.01) {
        return;
    }

    const float nonMonolithMask =
        1.0 - smoothstep(exfoliationThreshold - 0.05, exfoliationThreshold + 0.10, bedrockHardness) * 0.94;
    const float2 smoothGradient = smoothDomeField.yz;
    const float smoothSlopeMagnitude = length(smoothGradient);
    const float2 downslopeUnit = (smoothSlopeMagnitude > 1.0e-4) ? (-smoothGradient / smoothSlopeMagnitude)
                                                                 : float2(0.0, 1.0);

    // 1. Non-periodic angular frost-shattered cryoplanation tor benches (3 discrete irregular rocky steps!).
    float terraceOffsetMeters = 0.0;
    if (cryogenicScarpStrength > 0.01) {
        const float scarpSlopeGate =
            smoothstep(0.12, 0.24, smoothSlopeMagnitude) * (1.0 - smoothstep(0.56, 0.84, smoothSlopeMagnitude));
        const float riserWarp =
            evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00052 + float2(1.3, -2.7), 3u, seedSalt ^ 0x5193u) *
            85.0;
        const float warpedElevation = baselineElevationMeters + riserWarp;
        const float benchFirst = smoothstep(505.0, 545.0, warpedElevation) * 34.0;
        const float benchSecond = smoothstep(645.0, 688.0, warpedElevation) * 42.0;
        const float benchThird = smoothstep(795.0, 840.0, warpedElevation) * 38.0;
        const float torPatchMask = smoothstep(
            0.26, 0.70,
            evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00044 + float2(-2.9, 1.4), 2u, seedSalt ^ 0x6D41u) *
                    0.5 +
                0.5);
        terraceOffsetMeters =
            (benchFirst + benchSecond + benchThird - 42.0) * 0.55 * cryogenicScarpStrength * scarpSlopeGate *
            torPatchMask * coldZoneMask * nonMonolithMask;
    }

    // 2. Smooth irregular staggered downslope-convex solifluction tongue lobes strictly on coherent monotonic slopes.
    float lobeOffsetMeters = 0.0;
    if (solifluctionLobeStrength > 0.01) {
        const float monotonicSlopeGate = 1.0 - smoothstep(0.010, 0.028, abs(smoothDomeField.w));
        const float lobeSlopeGate =
            smoothstep(0.11, 0.19, smoothSlopeMagnitude) * (1.0 - smoothstep(0.28, 0.42, smoothSlopeMagnitude)) *
            monotonicSlopeGate;
        const float lobeMeters =
            evaluateStaggeredSolifluctionLobesMeters(domainHorizontalMeters, downslopeUnit, 350.0, seedSalt ^ 0x8C31u);
        lobeOffsetMeters = lobeMeters * solifluctionLobeStrength * lobeSlopeGate * coldZoneMask * nonMonolithMask;
    }

    targetOffsetMetersOut = terraceOffsetMeters + lobeOffsetMeters;
    weatheringMaskOut = (abs(terraceOffsetMeters) + abs(lobeOffsetMeters)) * 0.9;
}
