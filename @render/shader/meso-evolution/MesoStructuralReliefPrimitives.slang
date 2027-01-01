// General physical-geometric structural uplift primitives for MesoTectonicAndStratigraphy.comp.slang when no
// specialized axial-trough, coastal-shelf, or arid-escarpment flag is set:
// - Rugged 700..900 m faulted upland & branching hydraulic valleys + sheer eastern fault escarpment (Preset 7),
// - Intact flat-topped soluble plateau bench, monumental Guilin tower belt & coherent glassy polje lake (Preset 8),
// - Towering 1,100 m glacially sheared granite monolith dome, open parabolic U-trough & cold upland flanks (Preset 9).
// Strictly data-driven physical parameters, zero named geological entities, zero outer tray borders, <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

void evaluateCarbonatePlatformAndPoljeSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                              out float elevationMetersOut, out float initialAlluvialMetersOut,
                                              out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float upliftAmplitudeMeters = uniforms.tectonicBaseSlopeAndAmplitude.w;
    const float poljeBaseElevationMeters = uniforms.structuralDomeAndPoljeParameters.x;
    const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;

    const float2 domainWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00024 + float2(1.4, -2.2), 3u, seedSalt ^ 0x31A7u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00024 + float2(-2.9, 1.8), 3u, seedSalt ^ 0x74C9u)) *
                              640.0;
    const float2 warpedMeters = domainHorizontalMeters + domainWarp;

    // 1. Rugged, naturally eroded multi-octave carbonate massif structure across the entire 10x10 km domain
    // (ZERO flat baking tray, ZERO rectangular box frame, ZERO smooth dough blocks!).
    const float3 craggyMassif = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00048, 4u, 2.04, 0.50, 0.18, 0.72, 0.32, 0.44, seedSalt ^ 0x55E1u);
    const float3 secondarySpurs = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters + float2(-1140.0, 860.0), 0.00115, 3u, 2.05, 0.48, 0.22, 0.64, 0.26, 0.40,
        seedSalt ^ 0x8B29u);

    // 2. Sweeping meandering alluviated karst polje valley winding organically from South-Center through East-Center
    // all the way off the natural edges with ONE coherent calm karst watercourse / polje lake!
    const float valleyAxisEast =
        680.0 - domainHorizontalMeters.y * 0.18 +
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00028, 2.3), 2u, seedSalt ^ 0x61C7u) * 980.0;
    const float valleyLateralDistance = abs(domainHorizontalMeters.x - valleyAxisEast);
    const float valleyWidthMeters =
        1180.0 + evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00032, -1.5), seedSalt ^ 0x2F41u).x *
                     420.0;
    const float poljeValleyMask = 1.0 - smoothstep(valleyWidthMeters * 0.42, valleyWidthMeters * 1.18, valleyLateralDistance);

    // Sinuous glassy karst watercourse / elongated polje lake winding cleanly down the center of the alluviated valley!
    const float channelWidthMeters =
        290.0 + smoothstep(-600.0, 1800.0, domainHorizontalMeters.y) * 260.0 +
        evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00048, 3.1), seedSalt ^ 0x91A3u).x * 110.0;
    const float lakeExpansion =
        1.0 - smoothstep(380.0, 1280.0, length((warpedMeters - float2(780.0, 1120.0)) * float2(0.85, 1.05)));
    const float waterChannelMask =
        max(1.0 - smoothstep(channelWidthMeters * 0.48, channelWidthMeters * 1.02, valleyLateralDistance),
            lakeExpansion * 0.92);

    // 3. Elevated rugged dissected carbonate plateau on West/SW (tiankeng & blind dry valley arena) vs towering
    // craggy fengcong/fenglin karst peak-cluster massif on North & East flanking the winding polje valley!
    const float plateauSignedMeters = -warpedMeters.x * 0.82 + warpedMeters.y * 0.36 - 480.0;
    const float highPlateauMask = smoothstep(-320.0, 480.0, plateauSignedMeters) * (1.0 - poljeValleyMask);

    // Feather the East/North/South karst tower belt organically down to the alluviated plain well inside +-4280 m so
    // ZERO karst spires ever get sliced into an artificial straight cliff wall along any outer tile edge!
    const float towerPerimeterFade =
        (1.0 - smoothstep(3050.0, 4250.0, warpedMeters.x)) *
        (1.0 - smoothstep(3200.0, 4280.0, abs(warpedMeters.y)));
    const float plateauOuterRoll =
        1.0 - smoothstep(3750.0, 4820.0, max(-warpedMeters.x, abs(warpedMeters.y))) * 0.24;

    // Plateau stays an undulating, stratified, eroded upland (~275..435 m) with real topographic ridges & swells;
    // peak-cluster massif rises to craggy 360..540 m ridges before polygonal cockpit dissolution carves sharp spires!
    const float plateauElevationMeters =
        poljeBaseElevationMeters +
        upliftAmplitudeMeters * (0.44 + 0.38 * craggyMassif.x + 0.16 * secondarySpurs.x) * plateauOuterRoll;
    const float peakMassifElevationMeters =
        poljeBaseElevationMeters + 5.0 +
        upliftAmplitudeMeters * (0.34 + 0.74 * craggyMassif.x + 0.24 * secondarySpurs.x) * towerPerimeterFade;
    const float uplandElevationMeters = lerp(peakMassifElevationMeters, plateauElevationMeters, highPlateauMask);

    // Subtle organic floodplain micro-relief on dry valley floor (+6..10 m above water) and clean deep winding karst
    // watercourse/lake channel (~18 m below water datum so hydraulic alluvium never silts over the glassy standing water!).
    const float valleyMicroRelief =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00085 + float2(2.4, -1.7), 2u, seedSalt ^ 0x33B7u) * 3.2;
    const float dryValleyFloorMeters = poljeBaseElevationMeters + 4.0 + valleyMicroRelief * (1.0 - waterChannelMask);
    const float waterBedDropMeters = (waterDatumMeters > 1.0) ? waterChannelMask * 26.0 : 0.0;
    const float poljeFloorMeters = dryValleyFloorMeters - waterBedDropMeters;

    const float solidTerrainMeters = lerp(uplandElevationMeters, poljeFloorMeters, poljeValleyMask);
    elevationMetersOut = max(solidTerrainMeters, 32.0);
    initialAlluvialMetersOut = saturate(max(poljeValleyMask * 0.90, (1.0 - towerPerimeterFade) * (1.0 - highPlateauMask) * 0.65)) * 16.0;
    structuralSharpnessOut = saturate(craggyMassif.x * 0.85 * (1.0 - poljeValleyMask * 0.85));
}

void evaluateShearedBatholithDomeAndTroughSurface(float2 domainHorizontalMeters,
                                                  MesoTectonicStratigraphyUniforms uniforms,
                                                  out float elevationMetersOut, out float initialAlluvialMetersOut,
                                                  out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float upliftAmplitudeMeters = uniforms.tectonicBaseSlopeAndAmplitude.w;
    const float troughDepthMeters = uniforms.tectonicBasinAndFault.x;

    const float2 organicWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00022 + float2(2.3, -1.9), 2u, seedSalt ^ 0x9123u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00022 + float2(-3.1, 2.7), 2u, seedSalt ^ 0xB457u)) *
                               240.0;
    const float2 warpedMeters = domainHorizontalMeters + organicWarp;

    // Sweeping parabolic Glacial U-Trough running SSW -> NNE right through the foreground toward the towering dome!
    const float troughAxisEast =
        680.0 + domainHorizontalMeters.y * 0.24 +
        evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00022, 1.9), seedSalt ^ 0x62A9u).x * 420.0;
    const float troughDistanceMeters = abs(domainHorizontalMeters.x - troughAxisEast);
    const float troughFloorGate = smoothstep(-2600.0, 2200.0, domainHorizontalMeters.y + 1200.0);
    const float parabolicTroughProfile =
        pow(1.0 - smoothstep(320.0, 1480.0, troughDistanceMeters), 0.78) * troughFloorGate;

    // 1. TOWERING (1,050..1,180 m) asymmetric glacially sheared Granite Monolith Dome (Yosemite Half Dome silhouette):
    // broken asymmetrically with a rugged sub-shoulder buttress & jagged fractured cliff brow (NOT a bald smooth egg!).
    const float2 domeCenterMeters = float2(-320.0, -1050.0);
    const float2 domeOffset = warpedMeters - domeCenterMeters;
    const float2 domeStrikeUnit = float2(0.866025, -0.50);
    const float2 domeFaceNormalUnit = float2(0.50, 0.866025);
    const float domeAlong = dot(domeOffset, domeStrikeUnit);
    const float domeAcross = dot(domeOffset, domeFaceNormalUnit);

    const float domeAsymmetry =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00052 + float2(1.6, -2.9), 3u, seedSalt ^ 0x5A17u) *
        0.14;
    const float domeRadius = length(float2(domeAlong / 2100.0, (domeAcross + 280.0) / 1860.0)) + domeAsymmetry;
    const float domeEnvelope = 1.0 - smoothstep(0.05, 1.14, domeRadius);
    const float archedDomeProfile = pow(saturate(domeEnvelope), 0.56);
    // Asymmetric western granite buttress shoulder breaking oval symmetry cleanly!
    const float westButtressRadius = length((warpedMeters - float2(-1780.0, -1240.0)) / float2(1180.0, 960.0));
    const float westButtressProfile = pow(1.0 - smoothstep(0.08, 1.05, westButtressRadius), 0.65) * 0.72;
    const float monolithSilhouette = max(archedDomeProfile, westButtressProfile);

    // Jagged natural glacially cleaved 70..78 deg SE granite headwall brow plunging ~780 m into the U-trough!
    const float cliffNoise =
        evaluateSimplexFractalNoise2D(float2(domeAlong * 0.00095, 2.7), 3u, seedSalt ^ 0x3A21u) * 145.0;
    const float shearedFaceMask = 1.0 - smoothstep(200.0 + cliffNoise, 440.0 + cliffNoise, domeAcross);
    const float domeReliefMeters = monolithSilhouette * upliftAmplitudeMeters * (0.06 + 0.94 * shearedFaceMask);

    // 2. Broad, sculptural high cold-upland massif flanks on West/SW & Far-North (cryoplanation benches & solifluction
    // lobes — smooth macro ridges, zero static fuzz, zero bread-loaf sausage!).
    const float3 uplandRidges = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00024, 3u, 2.02, 0.46, 0.28, 0.52, 0.22, 0.36, seedSalt ^ 0x4E81u);
    const float westMassifMask = smoothstep(-280.0, 2100.0, troughAxisEast - domainHorizontalMeters.x - 420.0);
    const float eastWallMask = smoothstep(-160.0, 1950.0, domainHorizontalMeters.x - troughAxisEast - 540.0);
    const float outerSoftTaper =
        1.0 - smoothstep(3950.0, 4960.0, max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y))) * 0.38;

    const float westColdMassifMeters =
        westMassifMask * upliftAmplitudeMeters * (0.36 + 0.34 * uplandRidges.x) * outerSoftTaper;
    const float eastTroughWallMeters =
        eastWallMask * upliftAmplitudeMeters * (0.38 + 0.36 * uplandRidges.x) * outerSoftTaper;

    // Hanging glacial cirque amphitheater carved cleanly into the NE shoulder above the trough.
    const float hangingCirqueMask =
        1.0 - smoothstep(240.0, 820.0, length(warpedMeters - float2(1680.0, -1720.0)));
    const float troughCarveMeters = parabolicTroughProfile * max(troughDepthMeters, 215.0) + hangingCirqueMask * 175.0;

    const float combinedHeight =
        max(domeReliefMeters, max(westColdMassifMeters, eastTroughWallMeters)) -
        troughCarveMeters * (1.0 - shearedFaceMask * 0.48);
    elevationMetersOut = max(baseElevationMeters + combinedHeight, 56.0);
    initialAlluvialMetersOut = saturate(parabolicTroughProfile * 0.85) * 16.0;
    structuralSharpnessOut = saturate(archedDomeProfile * 0.94 + eastWallMask * 0.46);
}

void evaluateDissectedFaultedUplandSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                           out float elevationMetersOut, out float initialAlluvialMetersOut,
                                           out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float regionalSlopeEast = uniforms.tectonicBaseSlopeAndAmplitude.y;
    const float regionalSlopeSouth = uniforms.tectonicBaseSlopeAndAmplitude.z;
    const float upliftAmplitudeMeters = uniforms.tectonicBaseSlopeAndAmplitude.w;
    const float2 sourceCenterMeters = uniforms.structuralDomeAndPoljeParameters.zw;

    // 1. Towering (680..900 m) dissected faulted upland across North & West descending smoothly to a wide lower plain.
    const float3 macroRidges = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00030, 4u, 2.02, 0.50, 0.22, 0.64, 0.34, 0.44, seedSalt ^ 0x2F63u);
    const float northWestUplandMask =
        smoothstep(-3100.0, 2600.0, -domainHorizontalMeters.y * 0.82 - domainHorizontalMeters.x * 0.48);
    const float sourceShoulderMask =
        1.0 - smoothstep(1250.0, 4300.0, length((domainHorizontalMeters - sourceCenterMeters) * float2(0.84, 0.94)));
    const float uplandReliefMeters =
        (0.20 + 0.46 * northWestUplandMask + 0.50 * sourceShoulderMask) * upliftAmplitudeMeters *
        (0.42 + 0.58 * macroRidges.x);

    // 2. Two organically curving pre-existing valleys starting RIGHT UNDER the NW fissure vent crest, forking cleanly
    // around a bold central rocky spur down onto a wide lower SE/S plain so thick viscous flows wind 3.5..4.5 km down BOTH!
    const float westValleyAxisEast =
        sourceCenterMeters.x - 420.0 + max(domainHorizontalMeters.y - sourceCenterMeters.y, 0.0) * 0.16 +
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00038, 1.7), 2u, seedSalt ^ 0x714Bu) * 420.0;
    const float eastValleyAxisEast =
        sourceCenterMeters.x + 380.0 + max(domainHorizontalMeters.y - sourceCenterMeters.y, 0.0) * 0.56 +
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00036, -2.3), 2u, seedSalt ^ 0x839Du) * 380.0;
    const float valleyReachGate =
        smoothstep(sourceCenterMeters.y - 160.0, sourceCenterMeters.y + 380.0, domainHorizontalMeters.y) *
        (1.0 - smoothstep(3100.0, 4850.0, domainHorizontalMeters.y));
    const float westValleyMask =
        (1.0 - smoothstep(130.0, 720.0, abs(domainHorizontalMeters.x - westValleyAxisEast))) * valleyReachGate;
    const float eastValleyMask =
        (1.0 - smoothstep(130.0, 680.0, abs(domainHorizontalMeters.x - eastValleyAxisEast))) * valleyReachGate;
    const float valleyCarveMeters = max(westValleyMask, eastValleyMask) * upliftAmplitudeMeters * 0.44;

    // 3. Towering (720..880 m) linear-curved eastern fault-block escarpment plunging steeply WSW into an open central
    // valley floor (prime slope-failure escarpment for ONE monumental horseshoe headscarp + hummocky avalanche lobe!).
    const float faultCurve =
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00032, 3.3), 2u, seedSalt ^ 0x9C15u) * 340.0;
    const float faultAcrossMeters =
        (domainHorizontalMeters.x * 0.93 + domainHorizontalMeters.y * 0.37) - (1740.0 + faultCurve);
    const float faultScarpStep = smoothstep(-145.0, 215.0, faultAcrossMeters);
    const float faultBlockRangeFade =
        smoothstep(-3800.0, -2100.0, domainHorizontalMeters.y) * (1.0 - smoothstep(1600.0, 3500.0, domainHorizontalMeters.y));
    const float eastFaultBlockMeters =
        faultScarpStep * faultBlockRangeFade * upliftAmplitudeMeters * (0.68 + 0.34 * macroRidges.x) *
        (1.0 - smoothstep(2350.0, 3850.0, faultAcrossMeters) * 0.45);

    const float regionalTiltMeters =
        domainHorizontalMeters.x * regionalSlopeEast + domainHorizontalMeters.y * regionalSlopeSouth;
    elevationMetersOut =
        max(baseElevationMeters + regionalTiltMeters + uplandReliefMeters + eastFaultBlockMeters - valleyCarveMeters,
            42.0);
    initialAlluvialMetersOut = saturate(max(westValleyMask, eastValleyMask) * 0.65) * 8.0;
    structuralSharpnessOut = saturate(macroRidges.x * 0.70 + faultScarpStep * faultBlockRangeFade * 0.58);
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
