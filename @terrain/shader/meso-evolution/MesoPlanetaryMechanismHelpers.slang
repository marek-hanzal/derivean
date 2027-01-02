// World-locked planetary physical mechanism relief evaluators for Operator 1 and Operator 11 (dip-scarp bedding,
// concentric impact rings, macro anchor disruption, clustered soluble towers, batholith dome vaulting, strike
// fracture gorges, angular coastal headland spires, and thawed glacial moraine/kettle plains). Strictly
// physical-geometric mechanisms — zero named geological entities, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoCoastalReliefPrimitives.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Asymmetric dipping bedding relief (gentle dip-slope vs steeper scarp-face cuesta/hogback; #673).
float evaluateDipScarpBeddingReliefMeters(float2 worldHorizontalMeters, float signedElevationMeters,
                                          float localSeedSlope, float structuralWeight,
                                          MesoTectonicStratigraphyUniforms uniforms) {
    const float dipEast = uniforms.stratigraphyHardnessAndThickness.w;
    const float dipSouth = uniforms.stratigraphyDipLateralAndCaprock.x;
    const float dipMagnitude = length(float2(dipEast, dipSouth));
    const float dipActivity = smoothstep(0.025, 0.11, dipMagnitude) * saturate(structuralWeight);
    const float slopeBand = smoothstep(0.05, 0.24, localSeedSlope) * (1.0 - smoothstep(0.65, 1.10, localSeedSlope));
    if (dipActivity * slopeBand <= 1.0e-3) {
        return 0.0;
    }
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float strataContrast = saturate(uniforms.stratigraphyHardnessAndThickness.y);
    const float2 dipUnit = float2(dipEast, dipSouth) / max(dipMagnitude, 1.0e-4);
    const float2 strikeUnit = float2(-dipUnit.y, dipUnit.x);
    const float alongDipMeters = dot(worldHorizontalMeters, dipUnit);
    const float alongStrikeMeters = dot(worldHorizontalMeters, strikeUnit);
    const float strikeWarpMeters =
        evaluateSimplexFractalNoise2D(float2(alongStrikeMeters * 0.00055, alongDipMeters * 0.00035), 2u,
                                      seedSalt ^ 0x44495031u) *
        85.0;
    const float wavelengthMeters = clamp(max(uniforms.stratigraphyHardnessAndThickness.z, 24.0) / max(dipMagnitude, 0.04),
                                         220.0, 680.0);
    const float phaseRadians =
        ((alongDipMeters + strikeWarpMeters + signedElevationMeters * 0.35) / wavelengthMeters) * 6.28318530718;
    const float asymmetricProfile = sin(phaseRadians - 0.52 * sin(phaseRadians));
    return asymmetricProfile * (10.5 * (0.35 + 0.65 * strataContrast)) * dipActivity * slopeBand;
}

// World-locked concentric impact ring-scarp ledges and ejecta hummock texture (#679).
float evaluateConcentricImpactRingReliefMeters(float2 worldHorizontalMeters, float structuralWeight,
                                               MesoTectonicStratigraphyUniforms uniforms) {
    const float basinWeight = saturate(uniforms.planetaryImpactAndDipParameters.x);
    const float basinRadiusMeters = max(uniforms.planetaryImpactAndDipParameters.y, 0.0);
    const float activeWeight = basinWeight * smoothstep(0.08, 0.45, structuralWeight);
    if (activeWeight <= 1.0e-3 || basinRadiusMeters < 400.0) {
        return 0.0;
    }
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float cellSpanMeters = clamp(basinRadiusMeters * 2.4, 2400.0, 18000.0);
    const int2 baseCell = int2(floor(worldHorizontalMeters / cellSpanMeters));
    const float2 cellLocalMeters =
        (worldHorizontalMeters - (float2(baseCell) + float2(0.5, 0.5)) * cellSpanMeters);
    const float radialWarp =
        evaluateSimplexFractalNoise2D(worldHorizontalMeters * 0.0008, 2u, seedSalt ^ 0x494D5031u) * 110.0;
    const float ringSpacingMeters = clamp(basinRadiusMeters * 0.24, 340.0, 1600.0);
    const float radialDistanceMeters = length(cellLocalMeters) + radialWarp;
    const float ringPhase = (radialDistanceMeters / ringSpacingMeters) * 6.28318530718;
    const float ringScarp = sin(ringPhase - 0.42 * sin(ringPhase)) * 7.5;
    const float ejectaHummock =
        evaluateSimplexFractalNoise2D(worldHorizontalMeters * 0.0024 + float2(1.9, -2.6), 2u, seedSalt ^ 0x494D5032u) *
        4.2;
    const float cellFade = 1.0 - smoothstep(cellSpanMeters * 0.34, cellSpanMeters * 0.48, length(cellLocalMeters));
    return (ringScarp + ejectaHummock) * cellFade * activeWeight;
}

// World-locked Macro SurfaceAnchorSlot monotony disruption (#666): smooth bedrock benches/tors in gentle interiors.
float evaluateMacroAnchorDisruptionReliefMeters(float2 worldHorizontalMeters, float localSeedSlope,
                                                float bedrockHardness, float structuralAnchorWeight, uint seedSalt) {
    const float gentleInteriorGate = 1.0 - smoothstep(0.24, 0.54, localSeedSlope);
    const float activeWeight = smoothstep(0.14, 0.65, structuralAnchorWeight) * gentleInteriorGate;
    if (activeWeight <= 1.0e-3) {
        return 0.0;
    }
    static const float anchorCellSpanMeters = 620.0;
    const float2 gridPosition = worldHorizontalMeters / anchorCellSpanMeters;
    const int2 cellIndex = int2(floor(gridPosition));
    const float presenceGate = smoothstep(0.46, 0.86, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x414E4331u));
    if (presenceGate <= 1.0e-3) { return 0.0; }
    const float2 jitterOffset =
        (float2(hashLatticeCellUnit(cellIndex, seedSalt ^ 0x414E4332u),
                hashLatticeCellUnit(cellIndex, seedSalt ^ 0x414E4333u)) - float2(0.5, 0.5)) * 0.22;
    const float2 cellLocal = frac(gridPosition) - float2(0.5, 0.5) - jitterOffset;
    const float benchEnvelope = 1.0 - smoothstep(0.26, 0.94, length(cellLocal) * 2.65);
    const float steppedOutcrop = smoothstep(0.20, 0.72, benchEnvelope) * (3.2 + 4.8 * bedrockHardness);
    const float localDropStep =
        (hashLatticeCellUnit(cellIndex, seedSalt ^ 0x414E4334u) > 0.62 ? -0.55 : 1.0) * steppedOutcrop;
    return localDropStep * presenceGate * activeWeight;
}

// World-locked clustered soluble towers (MacroSolubleTowers): smooth lattice sugarloaf spires on humid low-slope
// carbonate provinces (zero tile-mean carbonate gate, smooth zero-seam inscribed cell support).
float evaluateClusteredSolubleTowerReliefMeters(float2 worldHorizontalMeters, float localSeedSlope,
                                                float solubleWeight, uint seedSalt) {
    const float activeWeight = smoothstep(0.18, 0.68, solubleWeight) * (1.0 - smoothstep(0.26, 0.58, localSeedSlope));
    if (activeWeight <= 1.0e-3) { return 0.0; }
    const float provinceWave =
        evaluateSimplexFractalNoise2D(worldHorizontalMeters * 0.00028 + float2(-1.9, 2.7), 2u, seedSalt ^ 0x5B29u) * 0.5 + 0.5;
    const float towerProvinceGate = 1.0 - smoothstep(0.36, 0.74, provinceWave);
    if (towerProvinceGate <= 1.0e-3) { return 0.0; }
    static const float towerCellSpanMeters = 740.0;
    const float2 gridPosition = worldHorizontalMeters / towerCellSpanMeters;
    const int2 cellIndex = int2(floor(gridPosition));
    const float presenceGate = smoothstep(0.34, 0.80, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x544F5731u));
    if (presenceGate <= 1.0e-3) { return 0.0; }
    const float2 jitterOffset =
        (float2(hashLatticeCellUnit(cellIndex, seedSalt ^ 0x544F5732u),
                hashLatticeCellUnit(cellIndex, seedSalt ^ 0x544F5733u)) - float2(0.5, 0.5)) * 0.20;
    const float2 cellLocal = frac(gridPosition) - float2(0.5, 0.5) - jitterOffset;
    const float shapeWarp =
        evaluateSimplexNoiseWithGradient2D(worldHorizontalMeters * 0.0042, seedSalt ^ 0x544F5734u).x * 0.08;
    const float towerProfile =
        evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.14, 0.92, length(cellLocal) * 2.65 + shapeWarp), 0.78);
    const float towerHeightMeters = lerp(24.0, 58.0, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x544F5735u));
    return towerProfile * towerHeightMeters * presenceGate * towerProvinceGate * activeWeight;
}

// World-locked intrusive batholith dome vault swells (MacroExfoliationDome) on hard felsic uplands.
float evaluateBatholithDomeVaultReliefMeters(float2 worldHorizontalMeters, float bedrockHardness,
                                             float exfoliationWeight, uint seedSalt) {
    const float activeWeight =
        smoothstep(0.16, 0.65, exfoliationWeight) * smoothstep(0.45, 0.78, bedrockHardness);
    if (activeWeight <= 1.0e-3) {
        return 0.0;
    }
    static const float domeCellSpanMeters = 2200.0;
    const float2 gridPosition = worldHorizontalMeters / domeCellSpanMeters;
    const int2 cellIndex = int2(floor(gridPosition));
    const float presenceGate = smoothstep(0.36, 0.80, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x444F4D31u));
    if (presenceGate <= 1.0e-3) {
        return 0.0;
    }
    const float2 jitterOffset =
        (float2(hashLatticeCellUnit(cellIndex, seedSalt ^ 0x444F4D32u),
                hashLatticeCellUnit(cellIndex, seedSalt ^ 0x444F4D33u)) -
         float2(0.5, 0.5)) *
        0.18;
    const float2 cellLocal = frac(gridPosition) - float2(0.5, 0.5) - jitterOffset;
    const float normalizedRadius = length(cellLocal) * 2.55;
    const float domeArch = evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.08, 0.94, normalizedRadius), 0.65);
    const float domeHeightMeters = lerp(22.0, 48.0, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x444F4D34u));
    return domeArch * domeHeightMeters * presenceGate * activeWeight;
}

// World-locked strike fracture gorge V-incision along high-strain upland corridors (MacroAlpineFaultGorge).
float evaluateStrikeFractureGorgeIncisionMeters(float2 worldHorizontalMeters, float localSeedSlope,
                                                float massWastingWeight, float structuralWeight,
                                                float strikeAzimuthRadians, uint seedSalt) {
    const float activeWeight =
        smoothstep(0.24, 0.72, massWastingWeight) * smoothstep(0.18, 0.65, structuralWeight) *
        smoothstep(0.14, 0.44, localSeedSlope);
    if (activeWeight <= 1.0e-3) {
        return 0.0;
    }
    const float cosineAngle = cos(strikeAzimuthRadians);
    const float sineAngle = sin(strikeAzimuthRadians);
    const float2 strikeCoordinates =
        float2(worldHorizontalMeters.x * cosineAngle + worldHorizontalMeters.y * sineAngle,
               -worldHorizontalMeters.x * sineAngle + worldHorizontalMeters.y * cosineAngle);
    const float meanderMeters =
        evaluateSimplexFractalNoise2D(float2(strikeCoordinates.x * 0.00045, strikeCoordinates.y * 0.00020), 2u,
                                      seedSalt ^ 0x474F5231u) *
        180.0;
    const float fractureSignal =
        evaluateSimplexNoiseWithGradient2D(
            float2(strikeCoordinates.x * 0.00022, (strikeCoordinates.y + meanderMeters) * 0.00085),
            seedSalt ^ 0x474F5232u)
            .x;
    const float gorgeCorridor = 1.0 - smoothstep(0.03, 0.22, abs(fractureSignal));
    return -gorgeCorridor * 16.0 * activeWeight;
}

// World-locked angular rocky headland spires & clefts strictly near high-slope competent shorelines (Transition 2).
float evaluateCoastalHeadlandSpireReliefMeters(float2 worldHorizontalMeters, float seedElevationMeters,
                                               float waterDatumMeters, float localSeedSlope, float bedrockHardness,
                                               float coastalWeight, uint seedSalt) {
    if (waterDatumMeters <= 1.0) {
        return 0.0;
    }
    const float heightAboveWater = seedElevationMeters - waterDatumMeters;
    const float shoreBand =
        smoothstep(-22.0, -3.0, heightAboveWater) * (1.0 - smoothstep(16.0, 48.0, heightAboveWater));
    const float cliffCompetence =
        smoothstep(0.18, 0.52, localSeedSlope) * smoothstep(0.45, 0.78, bedrockHardness) *
        smoothstep(0.20, 0.65, coastalWeight);
    const float activeWeight = shoreBand * cliffCompetence;
    if (activeWeight <= 1.0e-3) {
        return 0.0;
    }
    static const float spireCellSpanMeters = 920.0;
    const float2 gridPosition = worldHorizontalMeters / spireCellSpanMeters;
    const int2 cellIndex = int2(floor(gridPosition));
    const float presenceGate = smoothstep(0.56, 0.90, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x53505231u));
    if (presenceGate <= 1.0e-3) {
        return 0.0;
    }
    const float2 jitterOffset =
        (float2(hashLatticeCellUnit(cellIndex, seedSalt ^ 0x53505232u),
                hashLatticeCellUnit(cellIndex, seedSalt ^ 0x53505233u)) -
         float2(0.5, 0.5)) *
        0.18;
    const float2 spireCenterMeters = (float2(cellIndex) + float2(0.5, 0.5) + jitterOffset) * spireCellSpanMeters;
    const float rotationRadians = hashLatticeCellUnit(cellIndex, seedSalt ^ 0x53505234u) * 6.28318530718;
    const float spireHeight = lerp(14.0, 30.0, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x53505235u));
    const float rawSpire = evaluateAngularRockSpireMeters(worldHorizontalMeters, spireCenterMeters, float2(96.0, 72.0),
                                                          rotationRadians, spireHeight, 0.36, seedSalt ^ 0x53505236u);
    const float cellEnvelope =
        1.0 - smoothstep(0.28, 0.42, length(frac(gridPosition) - float2(0.5, 0.5) - jitterOffset));
    return rawSpire * cellEnvelope * presenceGate * activeWeight;
}

// World-locked thawed glacial moraine ridges & oval kettle depressions on gentle glaciated plains (#702).
float evaluateThawedGlacialMoraineKettleMeters(float2 worldHorizontalMeters, float smoothSlope,
                                               float heightAboveFreezeMeters, float localCryoMoraineWeight,
                                               float moraineKettleFactor, uint seedSalt) {
    const float thawZoneGate = 1.0 - smoothstep(-20.0, 180.0, heightAboveFreezeMeters);
    const float gentlePlainGate = 1.0 - smoothstep(0.08, 0.26, smoothSlope);
    const float activeWeight = saturate(localCryoMoraineWeight) * max(moraineKettleFactor, 0.35) * thawZoneGate *
                               gentlePlainGate;
    if (activeWeight <= 1.0e-3) {
        return 0.0;
    }
    const float moraineRidge =
        evaluateSimplexFractalNoise2D(worldHorizontalMeters * 0.0014 + float2(2.3, -1.7), 2u, seedSalt ^ 0x4D4F5231u) *
        7.5;
    static const float kettleCellSpanMeters = 380.0;
    const float2 gridPosition = worldHorizontalMeters / kettleCellSpanMeters;
    const int2 cellIndex = int2(floor(gridPosition));
    const float kettlePresence = smoothstep(0.42, 0.84, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x4B455431u));
    const float2 jitterOffset =
        (float2(hashLatticeCellUnit(cellIndex, seedSalt ^ 0x4B455432u),
                hashLatticeCellUnit(cellIndex, seedSalt ^ 0x4B455433u)) -
         float2(0.5, 0.5)) *
        0.18;
    const float2 cellLocal = frac(gridPosition) - float2(0.5, 0.5) - jitterOffset;
    const float kettleBowl = (1.0 - smoothstep(0.22, 0.88, length(cellLocal) * 2.65)) * kettlePresence;
    return (moraineRidge - kettleBowl * 9.5) * activeWeight;
}
