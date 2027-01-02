// Preset 5 (Coastal Cliffs & Embayments) physical-geometric structural relief primitives:
// Crisp fractured stratified coastal headlands with top-down hydraulic cliff-rim gullies, stepped marine terraces,
// low collapsed wave-cut shore platform right at sea level, sharp craggy angular rock spires & broken reefs (ZERO
// rounded marshmallow blobs!), wide sweeping crescentic sandy bay, seamless recurved sand spit with zero outline,
// and monotonically deepening seafloor. Zero named geological entities, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"
#include "meso-evolution/MesoTectonicReliefPrimitives.slang"

// Crisp angular multi-faceted cleaved rock spire / jagged sea-stack pinnacle (six intersecting oblique cleavage planes
// + asymmetric splintered ridge crown + optional central cleft -> zero rounded molar/marshmallow blobs!).
float evaluateAngularRockSpireMeters(float2 domainHorizontalMeters, float2 spireCenterMeters, float2 spireRadiiMeters,
                                     float rotationRadians, float spireHeightMeters, float cleftStrength,
                                     uint seedSalt) {
    const float2 deltaMeters = domainHorizontalMeters - spireCenterMeters;
    const float maximumBound = max(spireRadiiMeters.x, spireRadiiMeters.y) * 2.4 + 90.0;
    if (dot(deltaMeters, deltaMeters) > maximumBound * maximumBound) {
        return 0.0;
    }
    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);
    const float2 angularWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0085, seedSalt).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0085 + float2(3.1, -2.7), seedSalt ^ 0x41B9u).x) *
                               (min(spireRadiiMeters.x, spireRadiiMeters.y) * 0.24);
    const float2 scaled = (localMeters + angularWarp) / max(spireRadiiMeters, float2(24.0, 24.0));

    // Six oblique cleavage planes forming a sharp jagged prismatic rock pinnacle.
    const float planeA = scaled.x * 0.98 + scaled.y * 0.18;
    const float planeB = -scaled.x * 0.88 + scaled.y * 0.47;
    const float planeC = scaled.x * 0.28 + scaled.y * 0.96;
    const float planeD = -scaled.x * 0.42 - scaled.y * 0.91;
    const float planeE = scaled.x * 0.72 - scaled.y * 0.69 + 0.12;
    const float planeF = -scaled.x * 0.64 + scaled.y * 0.77 + 0.10;
    const float facetNorm = max(
        evaluateSmoothMaximum(
            evaluateSmoothMaximum(evaluateSmoothMaximum(planeA, planeB, 0.06),
                                  evaluateSmoothMaximum(planeC, planeD, 0.06), 0.06),
            evaluateSmoothMaximum(planeE, planeF, 0.07), 0.06),
        0.0);

    // Steep cleaved rock walls rising sharply to a craggy pointed/tilted knife-edge spire crest (NOT flat mushroom top!).
    const float wallRise = 1.0 - smoothstep(0.18, 1.08, facetNorm);
    const float pointedPeak = evaluateSafeMesoNonNegativePower(saturate(1.0 - facetNorm * 0.92), 0.72);
    const float tiltedRidgeCrown =
        saturate(0.76 + 0.28 * scaled.x - 0.16 * abs(scaled.y) +
                 0.22 * evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.014, seedSalt ^ 0x73D1u).x);
    const float cleftNotch =
        1.0 - cleftStrength * (1.0 - smoothstep(0.06, 0.28, abs(scaled.x - 0.08))) * smoothstep(0.25, 0.85, wallRise);
    return spireHeightMeters * (wallRise * 0.56 + pointedPeak * 0.44) * tiltedRidgeCrown * cleftNotch;
}

// Strictly monotonic stratified cliff wall rise so coastal headlands show crisp projecting horizontal/gently-tilted
// rock strata ledges & fractured breaks instead of blank smooth curtains.
float evaluateStratifiedCliffRise(float landProgress, float headlandCompetence, float strataPhaseShift) {
    const float clamped = saturate(landProgress);
    const float steepened = clamped / (clamped + (1.0 - clamped) * lerp(1.0, 0.44, headlandCompetence));
    const float baseRise = smoothstep(0.0, 1.0, steepened);
    const float scaledPhase = baseRise * 3.0 + strataPhaseShift * 0.10;
    const float bandIndex = floor(scaledPhase);
    const float bandFraction = scaledPhase - bandIndex;
    const float steppedRise =
        saturate((bandIndex + smoothstep(0.0, 1.0, smoothstep(0.0, 1.0, bandFraction)) - strataPhaseShift * 0.10) / 3.0);
    const float interior = evaluateSafeMesoNonNegativePower(saturate(sin(baseRise * 3.14159265)), 0.72);
    return saturate(lerp(baseRise, steppedRise, 0.56 * interior * headlandCompetence));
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

    // 1. Asymmetric jagged rocky coastline: monumental fractured West-Center headland, wide sweeping crescentic sandy
    //    bay across Center-East, crisp angular secondary rocky point on Far East, and pocket cove on Far West.
    const float broadCoastSweep =
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.x * 0.00022, 1.9), 3u, seedSalt ^ 0x3D17u) * 380.0;
    const float angularCliffNotch =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00175 + float2(2.4, -3.1), 3u, seedSalt ^ 0x892Fu) *
        295.0;
    const float geoCleftPrimaryRatio = (domainHorizontalMeters.x + 1480.0) / 165.0;
    const float geoCleftSecondaryRatio = (domainHorizontalMeters.x + 2360.0) / 120.0;
    const float geoCleftPrimary = exp(-(geoCleftPrimaryRatio * geoCleftPrimaryRatio)) * 590.0;
    const float geoCleftSecondary = exp(-(geoCleftSecondaryRatio * geoCleftSecondaryRatio)) * 340.0;

    const float mainHeadlandRatio = (domainHorizontalMeters.x + 1850.0) / 1360.0;
    const float eastPointRatio = (domainHorizontalMeters.x - 3650.0) / 1060.0;
    const float mainHeadland =
        exp(-(mainHeadlandRatio * mainHeadlandRatio)) * 2340.0 - geoCleftPrimary - geoCleftSecondary;
    const float eastPointHeadland = exp(-(eastPointRatio * eastPointRatio)) * 1680.0;
    const float promontoryMeters = max(mainHeadland, eastPointHeadland);
    const float headlandCompetence = smoothstep(240.0, 1180.0, promontoryMeters);

    const float mainBayRatio = (domainHorizontalMeters.x - 980.0) / 1450.0;
    const float westCoveRatio = (domainHorizontalMeters.x + 4150.0) / 920.0;
    const float mainBayRecess = exp(-(mainBayRatio * mainBayRatio)) * 1180.0;
    const float westCoveRecess = exp(-(westCoveRatio * westCoveRatio)) * 680.0;
    const float bayEmbaymentMask = saturate((mainBayRecess + westCoveRecess * 0.72) / 820.0);

    const float coastLineSouthMeters = shelfTransitionSouth + promontoryMeters - mainBayRecess - westCoveRecess +
                                       broadCoastSweep + angularCliffNotch * (0.18 + 0.88 * headlandCompetence);
    const float signedSeawardMeters = domainHorizontalMeters.y - coastLineSouthMeters;

    // Sheer stratified 60-78 deg fractured headland cliffs vs gentle wide 390 m crescentic sandy bay beach.
    const float shoreTransitionMeters = lerp(410.0, 56.0, headlandCompetence);
    const float rawLandProgress =
        1.0 - smoothstep(-shoreTransitionMeters, shoreTransitionMeters * 0.58, signedSeawardMeters);
    const float strataPhase =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00045, seedSalt ^ 0x52B7u).x * 1.4;
    const float landMask = evaluateStratifiedCliffRise(rawLandProgress, headlandCompetence, strataPhase);

    // 2. Crisp stratified tilted coastal tableland (175-315 m) with sharper stepped marine terraces & rim gullies!
    const float inlandDistanceMeters = max(-signedSeawardMeters, 0.0);
    const float tiltedPlateauBase = baseElevationMeters + domainHorizontalMeters.x * regionalSlopeEast +
                                    inlandDistanceMeters * abs(regionalSlopeSouth) * 1.24 + headlandCompetence * 72.0;
    const float3 inlandDissection = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00042, 4u, 2.02, 0.50, 0.18, 0.72, 0.24, 0.44, seedSalt ^ 0x5A2Bu);
    const float inlandRelief =
        (inlandDissection.x - 0.46) * 138.0 * smoothstep(240.0, 1550.0, inlandDistanceMeters);
    const float rawPlateauMeters = tiltedPlateauBase + inlandRelief;
    // Sharper angular stepped marine terrace risers across the coastal headlands (kills mushy transitions!).
    const float marineTerraceSteps =
        smoothstep(242.0, 258.0, rawPlateauMeters) * 32.0 + smoothstep(318.0, 336.0, rawPlateauMeters) * 30.0;

    // Top-down hydraulic erosion gullies (cliff-rim notches) incising steeply down through headland cliff rims!
    const float gullyFieldFirst = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(
            float2(domainHorizontalMeters.x * 0.0024 + domainHorizontalMeters.y * 0.00055,
                   domainHorizontalMeters.y * 0.00062),
            seedSalt ^ 0xC11Fu)
            .x,
        0.10);
    const float gullyFieldSecond = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(
            float2(domainHorizontalMeters.x * 0.0042 - domainHorizontalMeters.y * 0.00085,
                   domainHorizontalMeters.y * 0.0011 + 3.4),
            seedSalt ^ 0xD329u)
            .x,
        0.12);
    const float cliffRimGullyBand =
        headlandCompetence * smoothstep(-980.0, -90.0, signedSeawardMeters) *
        (1.0 - smoothstep(10.0, 120.0, signedSeawardMeters));
    const float clampedGullyFirst = saturate(gullyFieldFirst);
    const float cliffRimGulliesMeters =
        (clampedGullyFirst * clampedGullyFirst * clampedGullyFirst * 56.0 +
         evaluateSafeMesoNonNegativePower(saturate(gullyFieldSecond), 3.2) * 32.0) *
        cliffRimGullyBand;

    // Crisp incised coastal creek valley draining inland tableland cleanly into the wide central sandy bay.
    const float mainCreekAxisEast =
        960.0 + evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00038, 2.1), seedSalt ^ 0x4C11u).x *
                    680.0;
    const float mainCreekValley =
        (1.0 - smoothstep(110.0, 740.0, abs(domainHorizontalMeters.x - mainCreekAxisEast))) *
        smoothstep(-320.0, 680.0, -signedSeawardMeters);
    const float tributaryEastAxis = mainCreekAxisEast + 650.0 + (domainHorizontalMeters.y + 1800.0) * 0.42;
    const float tributaryValley =
        (1.0 - smoothstep(80.0, 440.0, abs(domainHorizontalMeters.x - tributaryEastAxis))) *
        (1.0 - smoothstep(-3400.0, -1600.0, domainHorizontalMeters.y));
    const float coastalValleyCutMeters =
        max(mainCreekValley, tributaryValley * 0.74) *
        lerp(96.0, 172.0, smoothstep(340.0, 2950.0, inlandDistanceMeters));

    // 3. Crisp low collapsed wave-cut rock abrasion shore platform (+2.2 .. +4.8 m) hugging exposed headland toes!
    const float platformEdgeNoise =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0046 + float2(1.8, -2.6), 2u, seedSalt ^ 0x71E3u);
    const float platformWidthMeters = 245.0 + platformEdgeNoise * 85.0;
    const float waveCutBenchMask =
        smoothstep(0.42, 0.74, headlandCompetence) * smoothstep(-35.0, 28.0, signedSeawardMeters) *
        (1.0 - smoothstep(platformWidthMeters * 0.68, platformWidthMeters, signedSeawardMeters));
    const float benchStepLedge = smoothstep(-0.25, 0.45, platformEdgeNoise) * 2.2;
    const float waveCutBenchElevation = waterDatumMeters + 2.4 + benchStepLedge;

    // 4. Sharp craggy angular fractured rock spires, twin cleft pinnacles & low jagged broken reef skerries!
    float rockSpireMeters = 0.0;
    rockSpireMeters = max(rockSpireMeters, evaluateAngularRockSpireMeters(
        domainHorizontalMeters, float2(-1900.0, 2500.0), float2(105.0, 74.0), 0.34, 128.0, 0.62, seedSalt ^ 0x101u));
    rockSpireMeters = max(rockSpireMeters, evaluateAngularRockSpireMeters(
        domainHorizontalMeters, float2(-1460.0, 2760.0), float2(68.0, 52.0), -0.62, 92.0, 0.25, seedSalt ^ 0x203u));
    rockSpireMeters = max(rockSpireMeters, evaluateAngularRockSpireMeters(
        domainHorizontalMeters, float2(-2460.0, 2140.0), float2(76.0, 54.0), 0.88, 78.0, 0.48, seedSalt ^ 0x307u));
    rockSpireMeters = max(rockSpireMeters, evaluateAngularRockSpireMeters(
        domainHorizontalMeters, float2(-1680.0, 2980.0), float2(52.0, 36.0), 1.24, 34.0, 0.15, seedSalt ^ 0x511u));
    rockSpireMeters = max(rockSpireMeters, evaluateAngularRockSpireMeters(
        domainHorizontalMeters, float2(-2180.0, 2660.0), float2(58.0, 40.0), -1.10, 28.0, 0.20, seedSalt ^ 0x613u));
    rockSpireMeters = max(rockSpireMeters, evaluateAngularRockSpireMeters(
        domainHorizontalMeters, float2(3540.0, 1740.0), float2(86.0, 60.0), -0.42, 104.0, 0.54, seedSalt ^ 0x409u));
    rockSpireMeters = max(rockSpireMeters, evaluateAngularRockSpireMeters(
        domainHorizontalMeters, float2(3280.0, 1980.0), float2(48.0, 36.0), 0.76, 36.0, 0.20, seedSalt ^ 0x715u));

    // 5. Seamless curved crescentic sandy beach + smooth C2 recurved barrier sand spit (ZERO hard outline!).
    const float beachRampZone = bayEmbaymentMask * smoothstep(-520.0, -40.0, signedSeawardMeters) *
                                (1.0 - smoothstep(140.0, 520.0, signedSeawardMeters));
    const float smoothBeachElevation =
        waterDatumMeters + lerp(13.0, -6.5, smoothstep(-380.0, 340.0, signedSeawardMeters));

    // Graceful emergent recurved barrier sand spit rising cleanly +4..7 m ABOVE sea level along its curved spine and
    // tapering smoothly into a delicate recurved sandy hook tip (ZERO blunt rectangle, ZERO artificial outline!).
    float spitProgress = 0.0;
    const float spitDistanceMeters = evaluateCurvedPathDistanceMeters(
        domainHorizontalMeters, float2(-760.0, 540.0), float2(1620.0, -60.0), -405.0, 130.0, spitProgress);
    const float spitHalfWidthMeters = lerp(240.0, 64.0, evaluateSafeMesoNonNegativePower(spitProgress, 0.82));
    const float spitCrossRatio = spitDistanceMeters / max(spitHalfWidthMeters, 34.0);
    const float spitTipTaper = 1.0 - smoothstep(0.78, 1.02, spitProgress);
    const float spitProfile = (1.0 - smoothstep(0.0, 1.48, spitCrossRatio)) * (0.20 + 0.80 * spitTipTaper);
    const float spitBarElevationMeters = waterDatumMeters - 6.0 + spitProfile * 25.5;

    const float backBeachZone =
        bayEmbaymentMask * smoothstep(-760.0, -280.0, signedSeawardMeters) *
        (1.0 - smoothstep(-160.0, 80.0, signedSeawardMeters));
    const float dunePhase = signedSeawardMeters * 0.028 +
                            evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0014, seedSalt ^ 0xA81Bu).x * 2.1;
    const float backBeachDunesMeters = backBeachZone * (0.5 + 0.5 * sin(dunePhase - 0.55 * sin(dunePhase))) * 18.0;

    // 6. Smooth monotonically deepening seafloor + smooth fusion of beach, shore platform, craggy spires, and spit.
    const float seafloorMeters =
        waterDatumMeters - 3.2 - smoothstep(0.0, 2400.0, max(signedSeawardMeters, 0.0)) * (shelfDropDepthMeters * 0.52);
    const float landElevationMeters =
        max(rawPlateauMeters + marineTerraceSteps - coastalValleyCutMeters - cliffRimGulliesMeters,
            waterDatumMeters + 12.0);
    float combinedElevation = lerp(seafloorMeters, landElevationMeters, landMask);
    combinedElevation =
        lerp(combinedElevation, max(combinedElevation * 0.22 + smoothBeachElevation * 0.78, smoothBeachElevation),
             beachRampZone * 0.88) +
        backBeachDunesMeters;
    combinedElevation = max(combinedElevation, lerp(combinedElevation, waveCutBenchElevation, waveCutBenchMask * 0.96));
    if (rockSpireMeters > 0.1) {
        combinedElevation = max(combinedElevation, waterDatumMeters - 4.0 + rockSpireMeters);
    }
    if (spitProfile > 0.001) {
        combinedElevation = evaluateSmoothMaximum(combinedElevation, spitBarElevationMeters, 2.2);
    }

    elevationMetersOut = max(combinedElevation, 28.0);
    initialAlluvialMetersOut = saturate(beachRampZone + spitProfile + mainCreekValley * 0.45) * 14.0;
    initialBackBeachSandMetersOut = saturate(backBeachZone + spitProfile * 0.90) * 14.0;
    structuralSharpnessOut =
        saturate(headlandCompetence * (1.0 - smoothstep(45.0, 320.0, abs(signedSeawardMeters))) +
                 smoothstep(6.0, 28.0, rockSpireMeters));
}
