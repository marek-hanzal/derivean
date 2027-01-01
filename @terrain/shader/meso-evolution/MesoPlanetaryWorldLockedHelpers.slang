// World-locked planetary-mode helpers for Operators 1, 9, and 11 when preserveSignedPlanetarySeed is active
// (worldOriginAndPlanetaryFlags.z > 0.5). Preserves bit-identical @catalog behavior when inactive. Strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Initializes per-texel material state (bedrockHardness, aeolianSandMeters, alluvialMeters, talusMeters) smoothly from
// the upsampled planetary seed masks and world-locked coordinates so Operator 6/3/4/9/11 act seamlessly across halos.
float4 evaluatePlanetarySeedInitialMaterial(float2 worldHorizontalMeters, float seedElevationMeters, float4 seedMasks,
                                            MesoTectonicStratigraphyUniforms uniforms) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float sandSupplyMeters = max(uniforms.basinFloorAndSandSupply.y, 0.0);
    const float2 rawWind = uniforms.basinFloorAndSandSupply.zw;
    const float2 windUnit = rawWind / max(length(rawWind), 1.0e-4);
    const float2 crossWindUnit = float2(-windUnit.y, windUnit.x);
    const float duneWavelengthMeters = max(uniforms.duneWavelengthAndWaterDatum.x, 120.0);
    const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;
    const float dryLandGate =
        (waterDatumMeters > 1.0)
            ? smoothstep(waterDatumMeters + 1.0, waterDatumMeters + 12.0, seedElevationMeters)
            : 1.0;

    float initialSandMeters = 0.0;
    if (sandSupplyMeters > 0.1 && seedMasks.x > 0.02 && dryLandGate > 0.01) {
        const float alongWindMeters = dot(worldHorizontalMeters, windUnit);
        const float crossWindMeters = dot(worldHorizontalMeters, crossWindUnit);
        const float phaseWarp =
            evaluateSimplexFractalNoise2D(worldHorizontalMeters * (0.45 / duneWavelengthMeters) + float2(1.7, -2.3), 2u,
                                          seedSalt ^ 0x4A91u) *
            1.65;
        const float primaryWave = sin((alongWindMeters / duneWavelengthMeters) * 6.28318530718 + phaseWarp);
        const float duneModulation = 0.55 + 0.45 * (0.5 + 0.5 * primaryWave);
        const float ergPatch =
            smoothstep(0.18, 0.78,
                       0.5 + 0.5 * evaluateSimplexNoiseWithGradient2D(
                                       float2(alongWindMeters * 0.00018, crossWindMeters * 0.00024),
                                       seedSalt ^ 0x6B3Du)
                                       .x);
        initialSandMeters = sandSupplyMeters * seedMasks.x * dryLandGate * duneModulation * (0.35 + 0.65 * ergPatch);
    }

    const float initialHardness = clamp(seedMasks.w, 0.12, 0.94);
    const float initialAlluvialMeters = saturate(seedMasks.y) * 10.0 * dryLandGate;
    const float initialTalusMeters = saturate(seedMasks.z) * 8.0 * dryLandGate;
    return float4(initialHardness, initialSandMeters, initialAlluvialMeters, initialTalusMeters);
}

// World-locked zero-mean sub-100 m micro-drainage & steep-scarp strata seed detail (strictly gated by local slope
// and dry subaerial elevation so flat plains/valleys/oceans stay dead-flat while slopes nucleate sharp branching
// dendritic hydraulic gullies identical across adjacent 2,048 m tile halos).
float evaluatePlanetarySeedStructuralReliefMeters(float2 worldHorizontalMeters, float seedElevationMeters,
                                                  float localSeedSlope, float4 seedMasks,
                                                  MesoTectonicStratigraphyUniforms uniforms) {
    const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;
    const float dryLandGate =
        (waterDatumMeters > 1.0)
            ? smoothstep(waterDatumMeters + 6.0, waterDatumMeters + 38.0, seedElevationMeters)
            : 1.0;
    const float slopeGate = smoothstep(0.16, 0.46, localSeedSlope);
    if (dryLandGate * slopeGate <= 1.0e-4) {
        return 0.0;
    }
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float signedElevationMeters = seedElevationMeters - uniforms.worldOriginAndPlanetaryFlags.w;
    const float hardness = clamp(seedMasks.w, 0.15, 0.95);

    // Isotropic domain-warped multi-scale drainage nucleation (zero periodic parallel ripples on gentle slopes!).
    const float2 warpMeters = float2(
        evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.0055 + float2(1.7, -2.3), seedSalt ^ 0x3191u).x,
        evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.0055 + float2(-2.9, 1.4), seedSalt ^ 0x52A7u).x) *
                              34.0;
    const float2 warpedWorld = worldHorizontalMeters + warpMeters;
    const float mediumNoise =
        evaluateSimplexNoiseWithGradient2D(warpedWorld * 0.017, seedSalt ^ 0x63B3u).x;
    const float fineNoise =
        evaluateSimplexNoiseWithGradient2D(warpedWorld * 0.041, seedSalt ^ 0x74C9u).x;
    const float rillSeedMeters = (mediumNoise * 0.42 + fineNoise * 0.25) * slopeGate;

    // Irregular domain-warped differential bedding ledges strictly on genuinely steep rock escarpments (> 24 deg).
    const float steepEscarpmentGate = smoothstep(0.45, 0.85, localSeedSlope);
    float strataLedge = 0.0;
    if (steepEscarpmentGate > 1.0e-4) {
        const float strataThicknessMeters = max(uniforms.stratigraphyHardnessAndThickness.z, 20.0);
        const float strataContrast = saturate(uniforms.stratigraphyHardnessAndThickness.y);
        const float strikeWarpMeters =
            evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.0038 + float2(4.1, -1.9), seedSalt ^ 0x85DFu).x *
            14.0;
        const float stratigraphicHeight = signedElevationMeters + strikeWarpMeters -
                                          worldHorizontalMeters.x * uniforms.stratigraphyHardnessAndThickness.w -
                                          worldHorizontalMeters.y * uniforms.stratigraphyDipLateralAndCaprock.x;
        const float strataSignal =
            evaluateSimplexNoiseWithGradient2D(
                float2(stratigraphicHeight / strataThicknessMeters, (warpedWorld.x - warpedWorld.y) * 0.00055),
                seedSalt ^ 0x96E5u)
                .x;
        strataLedge = strataSignal * (1.4 * strataContrast) * steepEscarpmentGate;
    }

    const float competenceGain = lerp(0.75, 1.25, hardness);
    return (rillSeedMeters + strataLedge) * competenceGain * dryLandGate;
}

// World-locked conjugate-fracture soluble dissolution depth field for planetary karst regimes (zero hardcoded coords).
float evaluateWorldLockedPlanetaryKarstDolineMeters(float2 worldHorizontalMeters, float fractureSpacingMeters,
                                                    float maximumDepthMeters, float azimuthRadians, uint seedSalt) {
    if (maximumDepthMeters <= 0.1) {
        return 0.0;
    }
    const float safeSpacing = max(fractureSpacingMeters, 180.0);
    const float cosineAngle = cos(azimuthRadians);
    const float sineAngle = sin(azimuthRadians);
    const float2 rotatedMeters =
        float2(worldHorizontalMeters.x * cosineAngle + worldHorizontalMeters.y * sineAngle,
               -worldHorizontalMeters.x * sineAngle + worldHorizontalMeters.y * cosineAngle);
    const float2 warpMeters = float2(
        evaluateSimplexFractalNoise2D(worldHorizontalMeters * (0.65 / safeSpacing) + float2(1.3, -2.1), 2u,
                                      seedSalt ^ 0x3A17u),
        evaluateSimplexFractalNoise2D(worldHorizontalMeters * (0.65 / safeSpacing) + float2(-2.7, 1.9), 2u,
                                      seedSalt ^ 0x7C53u)) *
                              (safeSpacing * 0.24);
    const float2 gridPosition = (rotatedMeters + warpMeters) / safeSpacing;
    const float2 cellLocal = frac(gridPosition) - float2(0.5, 0.5);
    const int2 cellIndex = int2(floor(gridPosition));
    const float cellActivation = hashLatticeCellUnit(cellIndex, seedSalt ^ 0x91B5u);
    const float2 jitterOffset =
        (float2(hashLatticeCellUnit(cellIndex, seedSalt ^ 0x52D1u),
                hashLatticeCellUnit(cellIndex, seedSalt ^ 0x84E3u)) -
         float2(0.5, 0.5)) *
        0.20;
    // Maximum jitter is +/-0.10, so minimum distance to any cell edge is 0.40 -> 0.40 * 2.60 = 1.04 > 0.92,
    // guaranteeing C^1-smooth zero value at every lattice cell boundary (zero hard cliff steps!).
    const float normalizedRadius = length(cellLocal - jitterOffset) * 2.60;
    const float basinMask = (1.0 - smoothstep(0.32, 0.92, normalizedRadius)) * smoothstep(0.42, 0.84, cellActivation);
    return basinMask * maximumDepthMeters;
}

// World-locked planetary exfoliation sheeting & cryoplanation frost-scarp benches relative to freezeElevationMeters.
void evaluateWorldLockedPlanetaryExfoliationAndCryogenic(float2 worldHorizontalMeters, float baselineElevationMeters,
                                                         float bedrockHardness, float4 smoothDomeField,
                                                         MesoExtendedOperatorUniforms uniforms,
                                                         out float targetOffsetMetersOut, out float maskMetersOut) {
    const float freezeElevationMeters = uniforms.cryogenicElevationAndStrengths.x;
    const float cryogenicScarpStrength = uniforms.cryogenicElevationAndStrengths.y;
    const float sheetingStrength = uniforms.exfoliationStrengthSpacingAndHardness.x;
    const float shellSpacingMeters = max(uniforms.exfoliationStrengthSpacingAndHardness.y, 18.0);
    const float hardnessThreshold = uniforms.exfoliationStrengthSpacingAndHardness.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    float exfoliationOffset = 0.0;
    float exfoliationMask = 0.0;
    if (sheetingStrength > 0.01) {
        const float competenceMask = smoothstep(hardnessThreshold - 0.06, hardnessThreshold + 0.14, bedrockHardness);
        const float convexityGate = smoothstep(0.005, 0.055, smoothDomeField.w);
        const float warpMeters =
            evaluateSimplexFractalNoise2D(worldHorizontalMeters * 0.00055 + float2(2.3, -1.7), 2u, seedSalt ^ 0x41B7u) *
            (shellSpacingMeters * 0.65);
        // Strictly C-infinity periodic exfoliation wave (zero frac() jump discontinuities across elevation contours!).
        const float shellAngleRadians =
            ((baselineElevationMeters + warpMeters) / shellSpacingMeters) * 6.28318530718;
        const float archWave = 0.46 * sin(shellAngleRadians) + 0.14 * sin(2.0 * shellAngleRadians - 0.45);
        exfoliationOffset = archWave * min(shellSpacingMeters * 0.12, 8.0) * competenceMask * convexityGate *
                            sheetingStrength;
        exfoliationMask = abs(exfoliationOffset) * 1.4;
    }

    float cryogenicOffset = 0.0;
    float cryogenicMask = 0.0;
    if (cryogenicScarpStrength > 0.01) {
        const float heightAboveFreeze = baselineElevationMeters - freezeElevationMeters;
        const float coldZoneMask = smoothstep(-55.0, 95.0, heightAboveFreeze);
        const float smoothSlope = length(smoothDomeField.yz);
        const float scarpSlopeGate = smoothstep(0.08, 0.22, smoothSlope) * (1.0 - smoothstep(0.48, 0.78, smoothSlope));
        const float benchWarp =
            evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.00034 + float2(1.3, -2.7), seedSalt ^ 0x5193u)
                .x *
            52.0;
        const float benchAngleRadians = ((heightAboveFreeze + benchWarp) / 135.0) * 6.28318530718;
        const float benchWave = 0.45 * sin(benchAngleRadians) + 0.15 * sin(2.0 * benchAngleRadians - 0.6);
        const float patchMask = smoothstep(
            0.28, 0.70,
            evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.00032 + float2(-2.9, 1.4), seedSalt ^ 0x6D41u)
                    .x *
                0.5 +
            0.5);
        cryogenicOffset = benchWave * 9.0 * cryogenicScarpStrength * scarpSlopeGate * patchMask * coldZoneMask;
        cryogenicMask = abs(cryogenicOffset) * 1.1;
    }

    targetOffsetMetersOut = exfoliationOffset + cryogenicOffset;
    maskMetersOut = exfoliationMask + cryogenicMask;
}
