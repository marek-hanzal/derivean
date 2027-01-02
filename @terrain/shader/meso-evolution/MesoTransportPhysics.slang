// Shared physical transport helpers for Operators 5 (GlacialTroughPass), 6 (AeolianTransportPass), and 7
// (CoastalAbrasionAndDriftPass) in MesoSurfaceTransportOperators.comp.slang.
// Builds on Hallet, Hunter & Bogen (1996), Werner (1995), Kroy, Sauermann & Herrmann (2002), Sunamura (1992), and
// Ashton, Murray & Arnoult (2001). Strictly physical-geometric mechanisms, strictly <= 250 lines.
#pragma once

#include "meso-evolution/MesoEvolutionTypes.slang"

// Computes upwind aerodynamic shadow in [0, 1] along -windUnit: an upwind crest casting a >14 deg separation angle
// shelters the lee slope so saltation flux collapses and deposits directly at the brink and slip-face.
float evaluateAeolianWindShadow(Sampler2D elevationTexture, int2 centerTexel, uint gridDimension, float centerElevation,
                                float2 windUnit, float cellSpacingMeters) {
    static const float probeDistancesTexels[5] = {1.5, 3.5, 7.0, 12.0, 20.0};
    static const float separationTangentLow = 0.16;
    static const float separationTangentHigh = 0.30;
    float maximumShadow = 0.0;
    [unroll]
    for (uint probeIndex = 0u; probeIndex < 5u; ++probeIndex) {
        const float distanceTexels = probeDistancesTexels[probeIndex];
        const int2 upwindTexel = centerTexel - int2(round(windUnit * distanceTexels));
        const float upwindElevation = sampleGridTexelNearest(elevationTexture, upwindTexel, gridDimension).x;
        const float horizonTangent =
            (upwindElevation - centerElevation) / max(distanceTexels * cellSpacingMeters, 1.0);
        const float distanceFade = 1.0 - float(probeIndex) * 0.12;
        maximumShadow = max(maximumShadow,
                            smoothstep(separationTangentLow, separationTangentHigh, horizonTangent) * distanceFade);
    }
    return saturate(maximumShadow);
}

// Evaluates directional wave fetch/exposure in [0, 1] by probing seaward along -waveDirectionUnit (open water = high
// fetch; protruding headlands block waves and shelter recessed embayments and spit lee zones).
float evaluateCoastalWaveExposure(Sampler2D elevationTexture, int2 centerTexel, uint gridDimension,
                                  float waterSurfaceElevationMeters, float2 waveDirectionUnit) {
    static const float fetchDistancesTexels[5] = {3.0, 8.0, 16.0, 28.0, 44.0};
    float openWaterFraction = 0.0;
    float weightSum = 0.0;
    [unroll]
    for (uint probeIndex = 0u; probeIndex < 5u; ++probeIndex) {
        const float distanceTexels = fetchDistancesTexels[probeIndex];
        const int2 seawardTexel = centerTexel - int2(round(waveDirectionUnit * distanceTexels));
        const float probeElevation = sampleGridTexelNearest(elevationTexture, seawardTexel, gridDimension).x;
        const float waterWeight =
            1.0 - smoothstep(waterSurfaceElevationMeters - 2.0, waterSurfaceElevationMeters + 5.0, probeElevation);
        const float tapWeight = 1.0 / (1.0 + float(probeIndex) * 0.35);
        openWaterFraction += waterWeight * tapWeight;
        weightSum += tapWeight;
    }
    return saturate(openWaterFraction / max(weightSum, 1.0e-4));
}

// Evaluates parabolic U-trough widening, cirque headwall steepening, and basal glacial scour (including submerged
// cold-coast glacial troughs down below seaLevelReference when per-cell planetary weights are active; #675).
void evaluateGlacialTroughStep(float centerElevation, float bedrockHardness, float localSlopeMagnitude,
                               float localConcavityNormalized, float averageNeighborElevation,
                               float effectiveOperatorWeight, bool usePerCellWeightMaps,
                               MesoTransportOperatorUniforms uniforms, float edgeBorderFade,
                               out float elevationDeltaMetersOut, out float talusDeltaMetersOut) {
    const float equilibriumElevationMeters = uniforms.glacialParameters.x;
    const float scourStrength = uniforms.glacialParameters.y;
    const float troughWideningFactor = uniforms.glacialParameters.z;
    const float cirqueHeadwallSteepening = uniforms.glacialParameters.w;
    const float resolutionScale = (uniforms.cellSpacingDomainAndWeights.w > 0.5) ? 0.22 : 1.0;
    const float waterDatumMeters = uniforms.aeolianDuneAndSlipFace.w;

    const float elevationAboveEquilibrium =
        usePerCellWeightMaps
            ? ((waterDatumMeters > 1.0)
                   ? smoothstep(max(waterDatumMeters - 150.0, 24.0), waterDatumMeters + 95.0, centerElevation)
                   : 1.0)
            : smoothstep(equilibriumElevationMeters - 120.0, equilibriumElevationMeters + 260.0, centerElevation);
    const float concavityMask = smoothstep(0.004, 0.095, localConcavityNormalized);
    const float lowerWallMask = smoothstep(0.18, 0.55, localSlopeMagnitude) *
                                (1.0 - smoothstep(0.65, 1.25, localSlopeMagnitude));
    const float cirqueZoneMask = smoothstep(equilibriumElevationMeters + 120.0, equilibriumElevationMeters + 520.0,
                                            centerElevation) *
                                 smoothstep(0.32, 0.85, localSlopeMagnitude);

    const float basalScour = scourStrength * concavityMask * (1.15 - 0.55 * bedrockHardness) * 1.45;
    const float parabolicWidening =
        troughWideningFactor * lowerWallMask * smoothstep(-0.01, 0.06, localConcavityNormalized) * 1.10;
    const float headwallRetreat = cirqueHeadwallSteepening * cirqueZoneMask * (1.0 - bedrockHardness * 0.45) * 0.95;
    const float smoothingBlend = (averageNeighborElevation - centerElevation) * concavityMask * 0.14;

    const float rawDeltaMeters =
        (-(basalScour + parabolicWidening + headwallRetreat) + smoothingBlend) * elevationAboveEquilibrium *
        effectiveOperatorWeight * resolutionScale * edgeBorderFade;
    elevationDeltaMetersOut = clamp(rawDeltaMeters, -4.5 * resolutionScale, 2.0 * resolutionScale);
    talusDeltaMetersOut =
        max(headwallRetreat * 0.35 * elevationAboveEquilibrium * effectiveOperatorWeight * resolutionScale, 0.0);
}

// Evaluates unified coastal beach <-> cliff abrasion, wave-cut platforms, and sheltered longshore beach/spit drift.
void evaluateCoastalAbrasionAndDriftStep(Sampler2D elevationTexture, Sampler2D materialTexture, int2 centerTexel,
                                         uint gridDimension, float centerElevation, float4 centerMaterial,
                                         float2 surfaceGradientEastSouth, float localSlopeMagnitude,
                                         float averageNeighborElevation, float effectiveOperatorWeight,
                                         bool isPlanetarySeed, MesoTransportOperatorUniforms uniforms,
                                         float edgeBorderFade, out float nextElevationMetersOut,
                                         out float4 nextMaterialOut) {
    const float resolutionScale = (uniforms.cellSpacingDomainAndWeights.w > 0.5) ? 0.20 : 1.0;
    const float waterLevelMeters = uniforms.coastalWaterAndWaves.x;
    const float waveEnergy = uniforms.coastalWaterAndWaves.y;
    const float2 rawWaveDirection = uniforms.coastalWaterAndWaves.zw;
    const float2 waveDirectionUnit = rawWaveDirection / max(length(rawWaveDirection), 1.0e-4);
    const float headlandAbrasionRate = uniforms.coastalAbrasionAndDrift.x;
    const float platformDepthMeters = uniforms.coastalAbrasionAndDrift.y;
    const float longshoreDriftRate = uniforms.coastalAbrasionAndDrift.z;
    const float beachWidthMeters = max(uniforms.coastalAbrasionAndDrift.w, 40.0);

    const float bedrockHardness = clamp(centerMaterial.x, 0.05, 0.98);
    const float heightAboveWater = centerElevation - waterLevelMeters;
    const float waveExposure =
        evaluateCoastalWaveExposure(elevationTexture, centerTexel, gridDimension, waterLevelMeters, waveDirectionUnit);
    // Universal Transition 2: continuous per-cell cliffRatio in [0..1] unifying flat sandy beaches <-> sheer cliffs.
    const float planetaryCliffRatio = saturate(
        smoothstep(0.08, 0.42, localSlopeMagnitude) * lerp(0.50, 1.30, bedrockHardness) * (0.45 + 0.55 * waveExposure));
    const float cliffAbrasionScale = isPlanetarySeed ? lerp(0.35, 1.35, planetaryCliffRatio) : 1.0;
    const float beachAccretionScale = isPlanetarySeed ? lerp(1.35, 0.28, planetaryCliffRatio) : 1.0;

    // 1. Wave-cut abrasion platform & basal cliff undercutting on exposed headlands and soft bay shores.
    //    Plane rocky cliff bases toward a visible low-tide shore bench (+1.8 m) rather than drowning them underwater,
    //    and protect tall craggy offshore rock spires (high bedrock hardness) from melting into blobs!
    const float platformElevationMeters = waterLevelMeters + max(platformDepthMeters * 0.55, 1.6);
    const float surfZoneBand =
        smoothstep(0.5, 4.5, heightAboveWater) * (1.0 - smoothstep(6.0, 28.0, heightAboveWater));
    const float cliffNotchBand =
        smoothstep(2.0, 7.0, heightAboveWater) * (1.0 - smoothstep(14.0, 58.0, heightAboveWater)) *
        smoothstep(0.18, 0.58, localSlopeMagnitude) * (1.0 - smoothstep(0.76, 0.92, bedrockHardness) * 0.72);
    const float rockErodibility = lerp(1.32, 0.24, bedrockHardness);

    float elevationDeltaMeters = 0.0;
    float alluvialDeltaMeters = 0.0;
    float beachSandDeltaMeters = 0.0;

    if (waveExposure > 0.28 && surfZoneBand > 0.01) {
        const float platformCutStrength =
            headlandAbrasionRate * waveEnergy * waveExposure * rockErodibility * surfZoneBand * 0.42 *
            cliffAbrasionScale;
        const float targetPlatformPull = clamp(platformElevationMeters - centerElevation, -6.0, 0.0);
        elevationDeltaMeters += targetPlatformPull * platformCutStrength;
    }

    // Undercutting retreat steepens hard headland faces into sheer wave-cut cliffs while carving back soft bays.
    if (waveExposure > 0.36 && cliffNotchBand > 0.01) {
        const float steepCliffUndercut =
            headlandAbrasionRate * waveEnergy * waveExposure * cliffNotchBand * lerp(2.2, 0.72, bedrockHardness) *
            cliffAbrasionScale;
        elevationDeltaMeters -= steepCliffUndercut;
    }

    // 2. Sheltered longshore drift deposition: smooth curved sandy pocket beaches & elongated barrier spits.
    const float shelterFactor = 1.0 - smoothstep(0.22, 0.78, waveExposure);
    const float beachElevationBand =
        smoothstep(-18.0, -4.0, heightAboveWater) * (1.0 - smoothstep(3.5, 18.0, heightAboveWater));
    const float gradientLength = length(surfaceGradientEastSouth);
    const float2 seawardNormal =
        gradientLength > 1.0e-4 ? (-surfaceGradientEastSouth / gradientLength) : (-waveDirectionUnit);
    const float2 coastTangentUnit = float2(-seawardNormal.y, seawardNormal.x);
    const float driftSign = (dot(waveDirectionUnit, coastTangentUnit) >= 0.0) ? 1.0 : -1.0;
    const float2 upDriftDirection = -coastTangentUnit * driftSign;

    // Sample up-drift shoreline elevation and exposure to drive spit extension from headland flanks into bays.
    const int2 upDriftTexel = centerTexel + int2(round(upDriftDirection * 4.0));
    const float upDriftElevation = sampleGridTexelNearest(elevationTexture, upDriftTexel, gridDimension).x;
    const float upDriftLandSource = smoothstep(waterLevelMeters - 6.0, waterLevelMeters + 16.0, upDriftElevation);
    const float upDriftMaterialAlluvial = sampleGridTexelNearest(materialTexture, upDriftTexel, gridDimension).z;
    const float spitPromotion =
        smoothstep(-10.0, -1.0, heightAboveWater) * (1.0 - smoothstep(0.5, 4.5, heightAboveWater)) *
        upDriftLandSource * smoothstep(0.32, 0.72, shelterFactor);

    const float beachProfileTarget =
        waterLevelMeters + lerp(-2.5, 6.5, saturate((averageNeighborElevation - waterLevelMeters + 8.0) / 24.0));
    const float beachFillFactor =
        longshoreDriftRate * waveEnergy * (shelterFactor * beachElevationBand + spitPromotion * 0.85) *
        saturate(beachWidthMeters / 260.0) * (1.0 - smoothstep(0.55, 0.85, bedrockHardness) * 0.75);
    const float beachAccretionMeters =
        (max(beachProfileTarget - centerElevation, 0.0) * beachFillFactor * 0.34 +
         spitPromotion * longshoreDriftRate * (0.65 + 0.04 * min(upDriftMaterialAlluvial, 12.0))) *
        beachAccretionScale;

    elevationDeltaMeters += beachAccretionMeters;
    // Gentle shoreline smoothing strictly inside soft sandy embayments (zero blur on hard headland cliffs!).
    const float softBeachSmooth =
        shelterFactor * beachElevationBand * (1.0 - smoothstep(0.42, 0.72, bedrockHardness)) * 0.22 *
        beachAccretionScale;
    elevationDeltaMeters += (averageNeighborElevation - centerElevation) * softBeachSmooth;

    const float scaledDelta =
        clamp(elevationDeltaMeters * effectiveOperatorWeight * resolutionScale * edgeBorderFade, -5.0, 3.8);
    nextElevationMetersOut = max(centerElevation + scaledDelta, 24.0);

    alluvialDeltaMeters = max(beachAccretionMeters * effectiveOperatorWeight * resolutionScale * edgeBorderFade, 0.0);
    // Dry upper beach & back-beach bar supplies sand for subsequent coastal aeolian foredune ridges.
    const float dryBackBeachMask =
        smoothstep(waterLevelMeters + 0.5, waterLevelMeters + 4.0, nextElevationMetersOut) *
        (1.0 - smoothstep(waterLevelMeters + 12.0, waterLevelMeters + 26.0, nextElevationMetersOut)) *
        smoothstep(0.28, 0.75, shelterFactor);
    beachSandDeltaMeters = alluvialDeltaMeters * 0.95 * dryBackBeachMask + dryBackBeachMask * 0.28 * resolutionScale;

    nextMaterialOut = float4(
        centerMaterial.x, min(centerMaterial.y + beachSandDeltaMeters, 64.0),
        min(centerMaterial.z + alluvialDeltaMeters, 64.0), centerMaterial.w);
}
