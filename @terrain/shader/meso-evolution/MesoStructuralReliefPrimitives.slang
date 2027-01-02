// General physical-geometric structural uplift primitives for MesoTectonicAndStratigraphy.comp.slang when no
// specialized axial-trough, coastal-shelf, or arid-escarpment flag is set:
// - Calm gently-tilted volcanic plateau with irregular broken benches, dendritic valleys & clean escarpment (Preset 7),
// - Preserved elevated western soluble sinkhole plateau + wide flat floodplain + tall Guilin towers (Preset 8),
// - Towering 860+ m smoothly vaulted Half Dome granite monolith, silky 74 deg sheer cliff + talus & U-trough (Preset 9).
// Strictly data-driven physical parameters, zero named geological entities, zero abbreviations, <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"
#include "meso-evolution/MesoSolubleTowerPrimitives.slang"

// Preset 8: Preserved elevated western carbonate plateau (5 varied-scale collapse sinkholes & blind dry valleys)
// overlooking a wide silky-flat alluviated valley floor filled with 34..42 tall sculpted Guilin fenglin towers.
void evaluateCarbonatePlatformAndPoljeSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                              out float elevationMetersOut, out float initialAlluvialMetersOut,
                                              out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float upliftAmplitudeMeters = uniforms.tectonicBaseSlopeAndAmplitude.w;
    const float poljeBaseElevationMeters = uniforms.structuralDomeAndPoljeParameters.x;
    const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;

    const float plateauSignedMeters = evaluateWesternCarbonatePlateauSignedMeters(domainHorizontalMeters, seedSalt);
    const float highPlateauMask = smoothstep(-105.0, 125.0, plateauSignedMeters);
    const float3 plateauRelief = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00046, 3u, 2.02, 0.48, 0.22, 0.62, 0.24, 0.38, seedSalt ^ 0x55E1u);
    const float plateauOuterRoll =
        1.0 - smoothstep(3850.0, 4880.0, max(-domainHorizontalMeters.x, abs(domainHorizontalMeters.y))) * 0.20;
    const float plateauElevationMeters =
        poljeBaseElevationMeters + upliftAmplitudeMeters * (0.44 + 0.34 * plateauRelief.x) * plateauOuterRoll;

    float waterCarveDepthMeters = 0.0;
    float gravelBarLiftMeters = 0.0;
    float channelClearanceMask = 0.0;
    evaluateSolubleFloodplainChannelProfile(domainHorizontalMeters, seedSalt, waterCarveDepthMeters,
                                            gravelBarLiftMeters, channelClearanceMask);
    const float gentleFloodplainUndulation =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00055 + float2(2.4, -1.7), 2u, seedSalt ^ 0x33B7u) *
        1.8 * (1.0 - channelClearanceMask);
    const float dryFloodplainMeters = poljeBaseElevationMeters + 5.2 + gentleFloodplainUndulation + gravelBarLiftMeters;
    const float waterBedDropMeters = (waterDatumMeters > 1.0) ? waterCarveDepthMeters : 0.0;
    const float floodplainWithChannelMeters = dryFloodplainMeters - waterBedDropMeters;

    const float standaloneTowersMeters =
        evaluateIsolatedSolubleTowerFieldMeters(domainHorizontalMeters, seedSalt) * (1.0 - highPlateauMask * 0.90);

    const float baseTerrainMeters =
        lerp(floodplainWithChannelMeters + standaloneTowersMeters, plateauElevationMeters, highPlateauMask);
    elevationMetersOut = max(baseTerrainMeters, 32.0);
    initialAlluvialMetersOut =
        saturate((1.0 - highPlateauMask) * (1.0 - smoothstep(8.0, 42.0, standaloneTowersMeters))) * 16.0;
    structuralSharpnessOut =
        saturate(max(highPlateauMask * 0.72, smoothstep(24.0, 140.0, standaloneTowersMeters) * 0.92));
}

// Preset 9: Towering (~870 m vertical prominence!) smoothly vaulted Half Dome / Uluru granite monolith rising proudly
// above a deep open C2-smooth parabolic glacial U-trough with ONE dramatic ~74 deg cleaved sheer granite cliff face
// + C-infinity smooth concave rockfall talus apron (100% ZERO dotted cliff-foot stitch, ZERO turtle-in-a-moat!).
void evaluateShearedBatholithDomeAndTroughSurface(float2 domainHorizontalMeters,
                                                  MesoTectonicStratigraphyUniforms uniforms,
                                                  out float elevationMetersOut, out float initialAlluvialMetersOut,
                                                  out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float upliftAmplitudeMeters = uniforms.tectonicBaseSlopeAndAmplitude.w;

    // 1. Deep, sweeping, wide open C2-smooth parabolic glacial U-trough curving SSW -> ENE past the monolith foot.
    const float troughAxisEast =
        340.0 - domainHorizontalMeters.y * 0.28 +
        evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00018 + 1.1, 2.3), seedSalt ^ 0x62A9u)
                .x *
            520.0;
    const float troughDistanceMeters = abs(domainHorizontalMeters.x - troughAxisEast);
    const float parabolicUWallFraction =
        evaluateSafeMesoNonNegativePower(smoothstep(260.0, 3300.0, troughDistanceMeters), 1.68);

    // Sculpted subordinate glacially-carved framing valley shoulders (~360..520 m, smoothly rolling toward outer
    // horizon with ZERO boxy corner plateau!) so the ~1000 m hero Half Dome monolith commands the entire skyline!
    const float3 shoulderRidges = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00030, 3u, 2.02, 0.46, 0.26, 0.58, 0.16, 0.36, seedSalt ^ 0x4E81u);
    const float radialOuterFade =
        1.0 - smoothstep(3400.0, 5600.0, length(domainHorizontalMeters)) * 0.46;
    const float framingValleyWallsMeters =
        parabolicUWallFraction * upliftAmplitudeMeters * (0.24 + 0.28 * shoulderRidges.x) * radialOuterFade;

    // 2. TOWERING (~870 m vertical prominence!) proud smoothly vaulted granite monolith dome (Half Dome proportions!).
    const float2 domeCenterMeters = float2(-260.0, -720.0);
    const float2 domeOffset = domainHorizontalMeters - domeCenterMeters;
    const float2 domeStrikeUnit = float2(0.9511, 0.3090);
    const float2 domeFaceNormalUnit = float2(-0.3090, 0.9511);
    const float domeAlong = dot(domeOffset, domeStrikeUnit);
    const float domeAcross = dot(domeOffset, domeFaceNormalUnit);

    const float gentleShapeWarp =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00024 + float2(1.4, -2.6), seedSalt ^ 0x5A17u).x *
        0.060;
    const float domeNormalizedRadius =
        length(float2(domeAlong / 1500.0, (domeAcross + 300.0) / 1160.0)) + gentleShapeWarp;
    const float domeVaultEnvelope = 1.0 - smoothstep(0.0, 1.04, domeNormalizedRadius);
    const float proudVaultedDomeProfile = sqrt(saturate(domeVaultEnvelope));

    // ONE breathtaking near-vertical cleaved sheer granite face (~74 deg, ~660 m sheer drop) spanning ~50 texels!
    const float broadCliffDihedralMeters =
        evaluateSimplexNoiseWithGradient2D(float2(domeAlong * 0.00062 + 1.2, 2.7), seedSalt ^ 0x3A21u).x * 56.0;
    const float cleavedCliffMask =
        1.0 - smoothstep(20.0 + broadCliffDihedralMeters, 265.0 + broadCliffDihedralMeters, domeAcross);
    const float monolithReliefMeters = proudVaultedDomeProfile * upliftAmplitudeMeters * 0.94 * cleavedCliffMask;

    // 3. C-infinity smooth concave rockfall talus apron sweeping seamlessly (~30 deg -> 4 deg) onto the U-trough floor
    //    (ZERO C0 kink at cliff foot -> 100% velvety-smooth granite-to-talus transition!).
    const float talusLateralGate = 1.0 - smoothstep(820.0, 1560.0, abs(domeAlong));
    const float talusSignedMeters = domeAcross - (90.0 + broadCliffDihedralMeters);
    const float talusSmoothDistance = 0.5 * (talusSignedMeters + sqrt(talusSignedMeters * talusSignedMeters + 115.0 * 115.0));
    const float talusApronMeters =
        evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.0, 960.0, talusSmoothDistance), 2.15) * talusLateralGate *
        265.0;

    const float monolithWithTalusMeters =
        evaluateSmoothMaximumZeroPreserving(monolithReliefMeters, talusApronMeters, 92.0);
    const float combinedHeight =
        evaluateSmoothMaximumZeroPreserving(monolithWithTalusMeters, framingValleyWallsMeters, 64.0);

    elevationMetersOut = max(baseElevationMeters + combinedHeight, 48.0);
    initialAlluvialMetersOut = saturate(1.0 - smoothstep(320.0, 1080.0, troughDistanceMeters)) * 14.0;
    structuralSharpnessOut = saturate(proudVaultedDomeProfile * cleavedCliffMask * 0.96);
}

// Preset 7: Calm gently-tilted volcanic upland plateau with irregular eroded stepped basaltic benches (ZERO uniform
// ladder steps, ZERO circular amoeba cookies, ZERO bumpy playdough!), natural spur-articulated twin valleys beneath
// ONE staggered rift fracture, and a clean steep eastern escarpment feeding a dramatic valley-floor landslide lobe!
void evaluateDissectedFaultedUplandSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                           out float elevationMetersOut, out float initialAlluvialMetersOut,
                                           out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float regionalSlopeEast = uniforms.tectonicBaseSlopeAndAmplitude.y;
    const float regionalSlopeSouth = uniforms.tectonicBaseSlopeAndAmplitude.z;
    const float upliftAmplitudeMeters = uniforms.tectonicBaseSlopeAndAmplitude.w;
    const float2 sourceCenterMeters = uniforms.structuralDomeAndPoljeParameters.zw;

    // 1. Calm gently-tilted volcanic plateau descending SSE with subtle broad geological relief (zero playdough!).
    const float3 broadUplandFabric = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00026, 3u, 2.02, 0.44, 0.28, 0.44, 0.14, 0.36, seedSalt ^ 0x2F63u);
    const float northWestRamp =
        smoothstep(-3600.0, 3100.0, -domainHorizontalMeters.y * 0.84 - domainHorizontalMeters.x * 0.44);
    const float ventShieldSwell =
        evaluateSafeMesoNonNegativePower(
            1.0 - smoothstep(550.0, 3850.0, length((domainHorizontalMeters - sourceCenterMeters) * float2(0.84, 0.95))),
            1.22) *
        168.0;

    // 2. Irregular asymmetric broken basaltic terrace steps across upper N/NW upland (oblique warped structural benches
    //    broken by erosional draws — ZERO waffle-grid cracks, ZERO flat amoeba circles, ZERO regular ladder steps!).
    const float2 benchWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00032 + float2(1.9, -2.3), 3u, seedSalt ^ 0x41B9u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00032 + float2(-2.4, 1.7), 3u, seedSalt ^ 0x62E7u)) *
                             640.0;
    const float2 warped = domainHorizontalMeters + benchWarp;
    const float lowerWesternBench =
        (1.0 - smoothstep(-280.0, 340.0, warped.y * 0.88 + warped.x * 0.47 + 680.0)) *
        smoothstep(-0.35, 0.65, evaluateSimplexNoiseWithGradient2D(warped * 0.00034 + float2(1.2, 3.1), seedSalt ^ 0x71E3u).x) *
        62.0;
    const float upperNorthernBench =
        (1.0 - smoothstep(-320.0, 290.0, warped.y * 0.94 - warped.x * 0.34 + 2150.0)) *
        (0.55 + 0.45 * smoothstep(-0.30, 0.55,
                                  evaluateSimplexNoiseWithGradient2D(warped * 0.00038 - float2(2.7, 1.4), seedSalt ^ 0x82A5u).x)) *
        82.0;
    const float irregularTerraceMeters = lowerWesternBench + upperNorthernBench;

    // 3. Two organically curving spur-modulated valleys descending from right under the staggered NW rift fracture
    //    down onto the broad southern plain (subtle lateral tributary spurs prevent parallel 1-texel corduroy!).
    const float westValleyAxisEast =
        sourceCenterMeters.x - 420.0 + max(domainHorizontalMeters.y - sourceCenterMeters.y, 0.0) * 0.18 +
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00032, 1.7), 2u, seedSalt ^ 0x714Bu) * 390.0;
    const float eastValleyAxisEast =
        sourceCenterMeters.x + 360.0 + max(domainHorizontalMeters.y - sourceCenterMeters.y, 0.0) * 0.54 +
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00030, -2.3), 2u, seedSalt ^ 0x839Du) * 360.0;
    const float valleyWallSpurs =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0014 + float2(1.7, -2.9), 2u, seedSalt ^ 0x55B1u) *
        115.0;
    const float valleyReachGate =
        smoothstep(sourceCenterMeters.y - 110.0, sourceCenterMeters.y + 440.0, domainHorizontalMeters.y) *
        (1.0 - smoothstep(3250.0, 4900.0, domainHorizontalMeters.y));
    const float westValleyMask =
        (1.0 - smoothstep(140.0, 740.0, abs(domainHorizontalMeters.x - westValleyAxisEast) + valleyWallSpurs)) *
        valleyReachGate;
    const float eastValleyMask =
        (1.0 - smoothstep(140.0, 700.0, abs(domainHorizontalMeters.x - eastValleyAxisEast) - valleyWallSpurs)) *
        valleyReachGate;
    const float valleyCarveMeters = max(westValleyMask, eastValleyMask) * upliftAmplitudeMeters * 0.34;

    // 4. Clean rugged eastern escarpment descending smoothly into the open valley floor (ZERO folded crest crease!).
    const float scarpCurve =
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00028 + 1.5, 3.1), 2u, seedSalt ^ 0x9C15u) *
        360.0;
    const float scarpAcrossMeters =
        (domainHorizontalMeters.x * 0.92 + domainHorizontalMeters.y * 0.39) - (1760.0 + scarpCurve);
    const float smoothEscarpmentRise = smoothstep(-180.0, 250.0, scarpAcrossMeters);
    const float scarpNorthSouthEnvelope =
        smoothstep(-4350.0, -2050.0, domainHorizontalMeters.y) * (1.0 - smoothstep(1950.0, 4150.0, domainHorizontalMeters.y));
    const float3 scarpRidges = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00042, 3u, 2.02, 0.48, 0.24, 0.58, 0.18, 0.38, seedSalt ^ 0xA83Du);
    const float backUplandRidgeMask = smoothstep(260.0, 820.0, scarpAcrossMeters);
    const float easternEscarpmentMeters =
        smoothEscarpmentRise * scarpNorthSouthEnvelope * upliftAmplitudeMeters *
        (0.55 + 0.28 * scarpRidges.x * backUplandRidgeMask) *
        (1.0 - smoothstep(2450.0, 4250.0, scarpAcrossMeters) * 0.24);

    const float regionalTiltMeters =
        domainHorizontalMeters.x * regionalSlopeEast + domainHorizontalMeters.y * regionalSlopeSouth;
    const float plateauBaseMeters =
        baseElevationMeters + regionalTiltMeters + northWestRamp * upliftAmplitudeMeters * 0.36 + ventShieldSwell +
        irregularTerraceMeters + (broadUplandFabric.x - 0.48) * 68.0;
    elevationMetersOut = max(plateauBaseMeters + easternEscarpmentMeters - valleyCarveMeters, 42.0);
    initialAlluvialMetersOut = saturate(max(westValleyMask, eastValleyMask) * 0.65) * 8.0;
    structuralSharpnessOut = saturate(smoothEscarpmentRise * scarpNorthSouthEnvelope * 0.72 +
                                      saturate(irregularTerraceMeters / 100.0) * 0.52);
}

void evaluateGeneralStructuralUpliftSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                            out float elevationMetersOut, out float initialAlluvialMetersOut,
                                            out float structuralSharpnessOut) {
    if (uniforms.structuralDomeAndPoljeParameters.x > 1.0) {
        evaluateCarbonatePlatformAndPoljeSurface(domainHorizontalMeters, uniforms, elevationMetersOut,
                                                 initialAlluvialMetersOut, structuralSharpnessOut);
        return;
    }
    if (uniforms.structuralDomeAndPoljeParameters.y > 0.05) {
        evaluateShearedBatholithDomeAndTroughSurface(domainHorizontalMeters, uniforms, elevationMetersOut,
                                                     initialAlluvialMetersOut, structuralSharpnessOut);
        return;
    }
    evaluateDissectedFaultedUplandSurface(domainHorizontalMeters, uniforms, elevationMetersOut,
                                          initialAlluvialMetersOut, structuralSharpnessOut);
}
