// Preset 5 (Coastal Cliffs & Embayments) physical-geometric structural relief primitives:
// Asymmetric organic rocky coastline with 1 monumental fractured stratified headland (stepped marine terraces,
// 55-75 deg sheer cliffs, flat wave-cut shore bench, 3 varied-size rugged offshore sea stacks), 1 wide sweeping
// crescentic sandy bay with a curved recurved longshore sand spit + lagoon + back-beach coastal dunes, 1 jagged
// secondary rocky point on the east flank, incised coastal creeks, and a smooth monotonically deepening seafloor.
// Strictly physical-geometric names, zero named geological entities, strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoTectonicReliefPrimitives.slang"

float evaluateSeaStackPillarMeters(float2 domainHorizontalMeters, float2 stackCenterMeters, float2 stackRadiiMeters,
                                   float stackHeightMeters, uint seedSalt) {
    const float2 offsetMeters = domainHorizontalMeters - stackCenterMeters;
    const float2 radialWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0052, seedSalt).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0052 + float2(3.1, -2.7), seedSalt ^ 0x41B9u).x) *
                              36.0;
    const float2 scaledOffset = (offsetMeters + radialWarp) / max(stackRadiiMeters, float2(30.0, 30.0));
    const float radialDistance = length(scaledOffset);
    const float pillarMask = 1.0 - smoothstep(0.58, 1.04, radialDistance);
    const float crownFacet =
        0.82 + 0.18 * evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0078, seedSalt ^ 0x73D1u).x;
    return pillarMask * stackHeightMeters * crownFacet;
}

void evaluateTiltedCoastalMarginSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                        out float elevationMetersOut, out float initialAlluvialMetersOut,
                                        out float initialBackBeachSandMetersOut, out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float regionalSlopeEast = uniforms.tectonicBaseSlopeAndAmplitude.y;
    const float regionalSlopeSouth = uniforms.tectonicBaseSlopeAndAmplitude.z;
    const float shelfTransitionSouth = uniforms.coastalShelfAndPromontory.x;
    const float shelfDropDepthMeters = uniforms.coastalShelfAndPromontory.y;
    const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;

    // 1. Asymmetric organic coastline (ZERO parallel uniform fingers!):
    // - Monumental fractured main headland projecting far seaward on West-Center (x ~ -1750 m),
    // - Wide deeply recessed crescentic sandy bay across Center-East (x ~ +800 m, width ~2.8 km),
    // - Smaller sharp jagged secondary rocky point on Far East (x ~ +3650 m),
    // - Gentle curved pocket cove on Far West (x ~ -4100 m).
    const float broadCoastSweep =
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.x * 0.00022, 1.9), 3u, seedSalt ^ 0x3D17u) * 380.0;
    const float angularCliffNotch =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00145 + float2(2.4, -3.1), 3u, seedSalt ^ 0x892Fu) *
        245.0;
    // Narrow recessed sea-geo indentation cut cleanly into the main headland front.
    const float geoCleft = exp(-pow((domainHorizontalMeters.x + 1480.0) / 185.0, 2.0)) * 520.0;

    const float mainHeadland = exp(-pow((domainHorizontalMeters.x + 1850.0) / 1380.0, 2.0)) * 2280.0 - geoCleft;
    const float eastPointHeadland = exp(-pow((domainHorizontalMeters.x - 3650.0) / 1080.0, 2.0)) * 1620.0;
    const float promontoryMeters = max(mainHeadland, eastPointHeadland);
    const float headlandCompetence = smoothstep(260.0, 1280.0, promontoryMeters);

    const float mainBayRecess = exp(-pow((domainHorizontalMeters.x - 980.0) / 1450.0, 2.0)) * 1180.0;
    const float westCoveRecess = exp(-pow((domainHorizontalMeters.x + 4150.0) / 920.0, 2.0)) * 680.0;
    const float bayEmbaymentMask = saturate((mainBayRecess + westCoveRecess * 0.72) / 820.0);

    const float coastLineSouthMeters = shelfTransitionSouth + promontoryMeters - mainBayRecess - westCoveRecess +
                                       broadCoastSweep + angularCliffNotch * (0.20 + 0.80 * headlandCompetence);
    const float signedSeawardMeters = domainHorizontalMeters.y - coastLineSouthMeters;

    // Sheer 55-75 deg wave-cut cliffs on hard headlands (~68 m ramp) vs wide silky 380 m crescentic sandy beaches!
    const float shoreTransitionMeters = lerp(420.0, 66.0, headlandCompetence);
    const float landMask = 1.0 - smoothstep(-shoreTransitionMeters, shoreTransitionMeters * 0.65, signedSeawardMeters);

    // 2. Stratified tilted coastal tableland (160-240 m above sea) with stepped marine terraces & coastal creeks!
    const float inlandDistanceMeters = max(-signedSeawardMeters, 0.0);
    const float tiltedPlateauBase = baseElevationMeters + domainHorizontalMeters.x * regionalSlopeEast +
                                    inlandDistanceMeters * abs(regionalSlopeSouth) * 1.15 + headlandCompetence * 54.0;
    const float3 inlandDissection = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00036, 4u, 2.0, 0.48, 0.24, 0.62, 0.28, 0.42, seedSalt ^ 0x5A2Bu);
    const float inlandRelief =
        (inlandDissection.x - 0.46) * 118.0 * smoothstep(380.0, 1950.0, inlandDistanceMeters);
    const float rawPlateauMeters = tiltedPlateauBase + inlandRelief;
    // Crisp stepped marine terrace strata across the coastal tableland.
    const float marineTerraceSteps =
        smoothstep(240.0, 266.0, rawPlateauMeters) * 28.0 + smoothstep(315.0, 342.0, rawPlateauMeters) * 26.0;

    // Winding incised coastal stream valley draining the inland plateau smoothly down into the wide central sandy bay!
    const float mainCreekAxisEast =
        960.0 + evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00038, 2.1), seedSalt ^ 0x4C11u).x * 680.0;
    const float mainCreekValley =
        (1.0 - smoothstep(130.0, 880.0, abs(domainHorizontalMeters.x - mainCreekAxisEast))) *
        smoothstep(-320.0, 720.0, -signedSeawardMeters);
    const float tributaryEastAxis =
        mainCreekAxisEast + 650.0 + (domainHorizontalMeters.y + 1800.0) * 0.42;
    const float tributaryValley =
        (1.0 - smoothstep(90.0, 520.0, abs(domainHorizontalMeters.x - tributaryEastAxis))) *
        (1.0 - smoothstep(-3400.0, -1600.0, domainHorizontalMeters.y));
    const float coastalValleyCutMeters =
        max(mainCreekValley, tributaryValley * 0.72) *
        lerp(92.0, 165.0, smoothstep(380.0, 3100.0, inlandDistanceMeters));

    // 3. Visible flat wave-cut rock abrasion shore platform (+1.6 .. +3.2 m) right at the base of exposed headlands!
    const float waveCutBenchMask =
        smoothstep(0.55, 0.84, headlandCompetence) * smoothstep(-25.0, 55.0, signedSeawardMeters) *
        (1.0 - smoothstep(135.0, 255.0, signedSeawardMeters));
    const float waveCutBenchElevation =
        waterDatumMeters + 2.2 +
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0065, seedSalt ^ 0x71E3u).x * 0.9;

    // 4. Three varied-size rugged sea stacks off main headland + one bold sea stack off east secondary point!
    float seaStackMeters = 0.0;
    seaStackMeters = max(seaStackMeters, evaluateSeaStackPillarMeters(domainHorizontalMeters, float2(-1920.0, 2460.0),
                                                                      float2(175.0, 130.0), 96.0, seedSalt ^ 0x101u));
    seaStackMeters = max(seaStackMeters, evaluateSeaStackPillarMeters(domainHorizontalMeters, float2(-1480.0, 2740.0),
                                                                      float2(105.0, 88.0), 64.0, seedSalt ^ 0x203u));
    seaStackMeters = max(seaStackMeters, evaluateSeaStackPillarMeters(domainHorizontalMeters, float2(-2480.0, 2120.0),
                                                                      float2(115.0, 92.0), 54.0, seedSalt ^ 0x307u));
    seaStackMeters = max(seaStackMeters, evaluateSeaStackPillarMeters(domainHorizontalMeters, float2(3520.0, 1680.0),
                                                                      float2(140.0, 110.0), 76.0, seedSalt ^ 0x409u));

    // 5. Wide velvety curved crescentic sandy beach + graceful recurved longshore sand spit & enclosed calm lagoon!
    const float beachRampZone = bayEmbaymentMask * smoothstep(-520.0, -40.0, signedSeawardMeters) *
                                (1.0 - smoothstep(140.0, 480.0, signedSeawardMeters));
    const float smoothBeachElevation =
        waterDatumMeters + lerp(13.5, -4.5, smoothstep(-380.0, 260.0, signedSeawardMeters));

    // Curved recurved barrier sand spit sweeping gracefully from the eastern side of the main headland across the bay!
    const float spitProgress = saturate((domainHorizontalMeters.x + 860.0) / 2380.0);
    const float spitArcSouth = 680.0 - sin(spitProgress * 2.45) * 460.0 - spitProgress * spitProgress * 440.0;
    const float spitHalfWidth = lerp(220.0, 108.0, spitProgress);
    const float spitEnvelope =
        smoothstep(-960.0, -560.0, domainHorizontalMeters.x) * (1.0 - smoothstep(1180.0, 1620.0, domainHorizontalMeters.x));
    const float spitMask =
        (1.0 - smoothstep(spitHalfWidth * 0.44, spitHalfWidth * 1.12, abs(domainHorizontalMeters.y - spitArcSouth))) *
        spitEnvelope;
    const float spitElevationMeters = waterDatumMeters + 11.5 + spitMask * 12.5;

    // Distinct low back-beach coastal aeolian dune ridges rising naturally behind the wide crescentic sandy bay!
    const float backBeachZone =
        bayEmbaymentMask * smoothstep(-760.0, -280.0, signedSeawardMeters) *
        (1.0 - smoothstep(-160.0, 80.0, signedSeawardMeters));
    const float dunePhase = signedSeawardMeters * 0.028 +
                            evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0014, seedSalt ^ 0xA81Bu).x * 2.1;
    const float backBeachDunesMeters = backBeachZone * (0.5 + 0.5 * sin(dunePhase - 0.55 * sin(dunePhase))) * 19.0;

    // 6. Smooth monotonically deepening open seafloor (ZERO clamping above sea level, calm uniform deep sea!).
    const float seafloorMeters =
        waterDatumMeters - 2.8 - smoothstep(0.0, 2400.0, max(signedSeawardMeters, 0.0)) * (shelfDropDepthMeters * 0.52);
    const float landElevationMeters =
        max(rawPlateauMeters + marineTerraceSteps - coastalValleyCutMeters, waterDatumMeters + 14.0);
    float combinedElevation = lerp(seafloorMeters, landElevationMeters, landMask);
    combinedElevation =
        lerp(combinedElevation, max(combinedElevation * 0.22 + smoothBeachElevation * 0.78, smoothBeachElevation),
             beachRampZone * 0.88) +
        backBeachDunesMeters;
    combinedElevation = max(combinedElevation, lerp(combinedElevation, waveCutBenchElevation, waveCutBenchMask * 0.94));
    if (seaStackMeters > 0.1) {
        combinedElevation = max(combinedElevation, waterDatumMeters - 3.0 + seaStackMeters);
    }
    if (spitMask > 0.02) {
        combinedElevation = lerp(combinedElevation, max(combinedElevation, spitElevationMeters),
                                 smoothstep(0.02, 0.22, spitMask));
    }

    elevationMetersOut = max(combinedElevation, 28.0);
    initialAlluvialMetersOut = saturate(beachRampZone + spitMask + mainCreekValley * 0.45) * 14.0;
    initialBackBeachSandMetersOut = saturate(backBeachZone + spitMask * 0.90) * 14.0;
    structuralSharpnessOut =
        saturate(headlandCompetence * (1.0 - smoothstep(50.0, 300.0, abs(signedSeawardMeters))) +
                 smoothstep(8.0, 36.0, seaStackMeters));
}
