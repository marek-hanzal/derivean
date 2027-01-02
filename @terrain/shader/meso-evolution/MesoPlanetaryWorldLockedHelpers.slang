// World-locked planetary-mode helpers for Operators 1, 9, and 11 when preserveSignedPlanetarySeed is active
// (worldOriginAndPlanetaryFlags.z > 0.5). Preserves bit-identical @catalog behavior when inactive. Strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"
#include "meso-evolution/MesoPlanetaryMechanismHelpers.slang"

// Initializes per-texel material state (bedrockHardness, aeolianSandMeters, alluvialMeters, talusMeters) smoothly from
// upsampled planetary seed masks, per-cell operator weights, and world-locked coordinates (zero cross-tile halo seam).
float4 evaluatePlanetarySeedInitialMaterial(float2 worldHorizontalMeters, float seedElevationMeters, float4 seedMasks,
                                            float4 operatorWeightsA, float4 operatorWeightsB, float4 operatorWeightsC,
                                            MesoTectonicStratigraphyUniforms uniforms) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const bool usePerCellWeightMaps = (uniforms.planetaryImpactAndDipParameters.w > 0.5);
    const float localAeolianWeight = usePerCellWeightMaps ? operatorWeightsA.w : 1.0;
    const float localTalusWeight = usePerCellWeightMaps ? operatorWeightsA.y : 1.0;
    const float localPiedmontWeight = usePerCellWeightMaps ? operatorWeightsC.z : 0.0;
    const float sandSupplyMeters =
        usePerCellWeightMaps ? (72.0 * localAeolianWeight) : max(uniforms.basinFloorAndSandSupply.y, 0.0);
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
    const float sandMask = usePerCellWeightMaps ? max(seedMasks.x, localAeolianWeight * 0.85) : seedMasks.x;
    if (sandSupplyMeters > 0.1 && sandMask > 0.02 && dryLandGate > 0.01) {
        const float alongWindMeters = dot(worldHorizontalMeters, windUnit);
        const float crossWindMeters = dot(worldHorizontalMeters, crossWindUnit);
        const float phaseWarp =
            evaluateSimplexFractalNoise2D(worldHorizontalMeters * (0.45 / duneWavelengthMeters) + float2(1.7, -2.3), 2u,
                                          seedSalt ^ 0x4A91u) *
            1.65;
        const float phaseRadians = (alongWindMeters / duneWavelengthMeters) * 6.28318530718 + phaseWarp;
        // Asymmetric slip-face megadune draa wave in deep hyper-arid ergs (smoothly reduces to sine in low supply).
        const float megaduneAsymmetry = usePerCellWeightMaps ? smoothstep(0.35, 0.85, localAeolianWeight) * 0.54 : 0.0;
        const float primaryWave = sin(phaseRadians - megaduneAsymmetry * sin(phaseRadians));
        const float duneModulation = lerp(0.55, 0.24, megaduneAsymmetry) +
                                     lerp(0.45, 0.76, megaduneAsymmetry) * (0.5 + 0.5 * primaryWave);
        const float ergPatch =
            smoothstep(0.18, 0.78,
                       0.5 + 0.5 * evaluateSimplexNoiseWithGradient2D(
                                       float2(alongWindMeters * 0.00018, crossWindMeters * 0.00024),
                                       seedSalt ^ 0x6B3Du)
                                       .x);
        initialSandMeters = sandSupplyMeters * sandMask * dryLandGate * duneModulation * (0.35 + 0.65 * ergPatch);
    }

    const float initialHardness = clamp(seedMasks.w, 0.12, 0.94);
    const float alluvialFactor = saturate(max(seedMasks.y, localPiedmontWeight * 0.85));
    const float talusFactor = saturate(max(seedMasks.z, localTalusWeight * 0.55 * seedMasks.z));
    const float initialAlluvialMeters = alluvialFactor * 12.0 * dryLandGate;
    const float initialTalusMeters = talusFactor * 8.0 * dryLandGate;
    return float4(initialHardness, initialSandMeters, initialAlluvialMeters, initialTalusMeters);
}

// World-locked planetary seed structural relief & mechanism nucleation (strictly smooth C1/C-infinity across halos).
float evaluatePlanetarySeedStructuralReliefMeters(float2 worldHorizontalMeters, float seedElevationMeters,
                                                  float localSeedSlope, float4 seedMasks, float4 operatorWeightsA,
                                                  float4 operatorWeightsB, float4 operatorWeightsC,
                                                  MesoTectonicStratigraphyUniforms uniforms) {
    const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;
    const float dryLandGate =
        (waterDatumMeters > 1.0)
            ? smoothstep(waterDatumMeters + 6.0, waterDatumMeters + 38.0, seedElevationMeters)
            : 1.0;
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float signedElevationMeters = seedElevationMeters - uniforms.worldOriginAndPlanetaryFlags.w;
    const float hardness = clamp(seedMasks.w, 0.15, 0.95);
    const bool usePerCellWeightMaps = (uniforms.planetaryImpactAndDipParameters.w > 0.5);

    const float coastalWeight = usePerCellWeightMaps ? operatorWeightsB.x : 0.0;
    const float solubleWeight = usePerCellWeightMaps ? operatorWeightsB.z : 0.0;
    const float massWastingWeight = usePerCellWeightMaps ? operatorWeightsB.w : 0.0;
    const float exfoliationWeight = usePerCellWeightMaps ? operatorWeightsC.x : 0.0;
    const float structuralWeight =
        usePerCellWeightMaps
            ? operatorWeightsC.w
            : max(uniforms.planetaryImpactAndDipParameters.x, uniforms.planetaryImpactAndDipParameters.z);

    // Coastal angular headland spires act directly in the shoreline band [-22..+48 m] around waterDatumMeters.
    float totalReliefMeters = evaluateCoastalHeadlandSpireReliefMeters(
        worldHorizontalMeters, seedElevationMeters, waterDatumMeters, localSeedSlope, hardness, coastalWeight, seedSalt);
    if (dryLandGate <= 1.0e-4) {
        return totalReliefMeters;
    }

    const float slopeGate = smoothstep(0.16, 0.46, localSeedSlope);
    float slopeSculptedMeters = 0.0;
    if (slopeGate > 1.0e-4) {
        // Isotropic domain-warped multi-scale drainage nucleation (zero periodic parallel ripples on gentle slopes!).
        const float2 warpMeters = float2(
            evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.0055 + float2(1.7, -2.3), seedSalt ^ 0x3191u).x,
            evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.0055 + float2(-2.9, 1.4), seedSalt ^ 0x52A7u).x) *
                                  34.0;
        const float2 warpedWorld = worldHorizontalMeters + warpMeters;
        const float mediumNoise = evaluateSimplexNoiseWithGradient2D(warpedWorld * 0.017, seedSalt ^ 0x63B3u).x;
        const float fineNoise = evaluateSimplexNoiseWithGradient2D(warpedWorld * 0.041, seedSalt ^ 0x74C9u).x;
        const float rillSeedMeters = (mediumNoise * 0.42 + fineNoise * 0.25) * slopeGate;

        const float steepEscarpmentGate = smoothstep(0.45, 0.85, localSeedSlope);
        float strataLedge = 0.0;
        if (steepEscarpmentGate > 1.0e-4) {
            const float strataThicknessMeters = max(uniforms.stratigraphyHardnessAndThickness.z, 20.0);
            const float strataContrast = saturate(uniforms.stratigraphyHardnessAndThickness.y);
            const float strikeWarpMeters =
                evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.0038 + float2(4.1, -1.9),
                                                   seedSalt ^ 0x85DFu)
                    .x *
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
        slopeSculptedMeters = (rillSeedMeters + strataLedge) * lerp(0.75, 1.25, hardness);
    }

    // World-locked planetary mechanisms: dip-scarp bedding, concentric impact rings, macro anchor disruption,
    // clustered soluble towers, batholith dome vaults, and high-strain strike fracture gorges.
    const float dipScarpMeters = evaluateDipScarpBeddingReliefMeters(
        worldHorizontalMeters, signedElevationMeters, localSeedSlope, structuralWeight, uniforms);
    const float impactRingMeters =
        evaluateConcentricImpactRingReliefMeters(worldHorizontalMeters, structuralWeight, uniforms);
    const float macroAnchorMeters = evaluateMacroAnchorDisruptionReliefMeters(
        worldHorizontalMeters, localSeedSlope, hardness, structuralWeight, seedSalt);
    const float solubleTowerMeters =
        evaluateClusteredSolubleTowerReliefMeters(worldHorizontalMeters, localSeedSlope, solubleWeight, seedSalt);
    const float batholithDomeMeters =
        evaluateBatholithDomeVaultReliefMeters(worldHorizontalMeters, hardness, exfoliationWeight, seedSalt);
    const float fractureGorgeMeters = evaluateStrikeFractureGorgeIncisionMeters(
        worldHorizontalMeters, localSeedSlope, massWastingWeight, structuralWeight,
        uniforms.tectonicBasinAndFault.z, seedSalt);

    totalReliefMeters += (slopeSculptedMeters + dipScarpMeters + impactRingMeters + macroAnchorMeters +
                          solubleTowerMeters + batholithDomeMeters + fractureGorgeMeters) *
                         dryLandGate;
    return totalReliefMeters;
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

// World-locked planetary batholith exfoliation arch shells, cryoplanation frost-scarp benches, and thawed moraine/kettle.
void evaluateWorldLockedPlanetaryExfoliationAndCryogenic(float2 worldHorizontalMeters, float baselineElevationMeters,
                                                         float bedrockHardness, float4 smoothDomeField,
                                                         float localExfoliationWeight, float localCryoMoraineWeight,
                                                         float moraineKettleFactor,
                                                         MesoExtendedOperatorUniforms uniforms,
                                                         out float targetOffsetMetersOut, out float maskMetersOut) {
    const float freezeElevationMeters = uniforms.cryogenicElevationAndStrengths.x;
    const float shellSpacingMeters = max(uniforms.exfoliationStrengthSpacingAndHardness.y, 18.0);
    const float hardnessThreshold = uniforms.exfoliationStrengthSpacingAndHardness.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;
    const float smoothSlope = length(smoothDomeField.yz);

    float exfoliationOffset = 0.0;
    float exfoliationMask = 0.0;
    if (localExfoliationWeight > 0.01) {
        const float competenceMask = smoothstep(hardnessThreshold - 0.10, hardnessThreshold + 0.14, bedrockHardness);
        const float convexityGate = smoothstep(-0.002, 0.042, smoothDomeField.w);
        const float warpMeters =
            evaluateSimplexFractalNoise2D(worldHorizontalMeters * 0.00055 + float2(2.3, -1.7), 2u, seedSalt ^ 0x41B7u) *
            (shellSpacingMeters * 0.65);
        // Sculpted C-infinity vaulted curved exfoliation arch shells on hard felsic batholith domes (zero frac() seams!).
        const float shellAngleRadians =
            ((baselineElevationMeters + warpMeters) / shellSpacingMeters) * 6.28318530718;
        const float archWave = 0.52 * sin(shellAngleRadians) + 0.18 * sin(2.0 * shellAngleRadians - 0.48);
        const float broadPlateBias =
            evaluateSimplexFractalNoise2D(worldHorizontalMeters * 0.00038 + float2(-1.4, 2.8), 2u, seedSalt ^ 0x42C9u) *
            0.35;
        const float archAmplitudeMeters = min(shellSpacingMeters * 0.22, 18.0);
        exfoliationOffset = (archWave + broadPlateBias) * archAmplitudeMeters * competenceMask *
                            lerp(0.35, 1.0, convexityGate) * localExfoliationWeight;
        exfoliationMask = abs(exfoliationOffset) * 1.5;
    }

    float cryogenicOffset = 0.0;
    float cryogenicMask = 0.0;
    if (localCryoMoraineWeight > 0.01) {
        const float heightAboveFreeze = baselineElevationMeters - freezeElevationMeters;
        const float coldZoneMask = smoothstep(-55.0, 95.0, heightAboveFreeze);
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
        const float scarpOffset = benchWave * 9.5 * localCryoMoraineWeight * scarpSlopeGate * patchMask * coldZoneMask;
        const float moraineKettleOffset = evaluateThawedGlacialMoraineKettleMeters(
            worldHorizontalMeters, smoothSlope, heightAboveFreeze, localCryoMoraineWeight, moraineKettleFactor,
            seedSalt);
        cryogenicOffset = scarpOffset + moraineKettleOffset;
        cryogenicMask = abs(cryogenicOffset) * 1.15;
    }

    targetOffsetMetersOut = exfoliationOffset + cryogenicOffset;
    maskMetersOut = exfoliationMask + cryogenicMask;
}
