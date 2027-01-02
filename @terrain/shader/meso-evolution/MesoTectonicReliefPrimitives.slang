// Shared tectonic fault-throw, smooth longitudinal hydraulic grade, and Preset 4 (Alluvial Valley & Multi-Distributary
// Delta) structural relief primitives. Strictly physical-geometric names, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "meso-evolution/MesoAlluvialDeltaPrimitives.slang"

// Smooth continuous non-kinked longitudinal hydraulic water surface elevation: dead-level laterally across the entire
// floodplain, active meanders, and cutoff-loop basin, descending monotonically into the flat receiving basin.
float evaluateSmoothHydraulicGradeMeters(float2 domainHorizontalMeters, float standingWaterDatumMeters,
                                         float channelWaterGradeSlope, float shelfTransitionNorthSouthMeters,
                                         float axialTroughChannelWidthMeters, float axialTroughMeanderAmplitudeMeters,
                                         uint seedSalt) {
    if (standingWaterDatumMeters <= 0.0) {
        return 0.0;
    }
    if (channelWaterGradeSlope <= 1.0e-6 || axialTroughChannelWidthMeters <= 1.0) {
        return standingWaterDatumMeters;
    }
    const float axisEastMeters =
        evaluateSinuousTroughAxisEastMeters(domainHorizontalMeters.y, axialTroughMeanderAmplitudeMeters, seedSalt);
    const float lateralDistanceMeters = abs(domainHorizontalMeters.x - axisEastMeters);
    const float upstreamDistanceMeters = max(shelfTransitionNorthSouthMeters - domainHorizontalMeters.y, 0.0);
    const float smoothUpstreamRise =
        upstreamDistanceMeters * smoothstep(0.0, 950.0, upstreamDistanceMeters) * channelWaterGradeSlope;
    const float troughCorridorFactor =
        1.0 - smoothstep(axialTroughChannelWidthMeters * 1.05, axialTroughChannelWidthMeters * 1.55,
                         lateralDistanceMeters);
    const float receivingBasinFactor =
        smoothstep(shelfTransitionNorthSouthMeters - 650.0, shelfTransitionNorthSouthMeters + 300.0,
                   domainHorizontalMeters.y);
    return standingWaterDatumMeters + smoothUpstreamRise * max(troughCorridorFactor, receivingBasinFactor);
}

float evaluateTectonicFaultAndTiltMeters(float2 domainHorizontalMeters, float faultThrowMeters,
                                         float faultAzimuthRadians, float faultCurveAmplitudeMeters,
                                         float blockTiltDifferential, uint seedSalt) {
    if (abs(faultThrowMeters) <= 0.01 && abs(blockTiltDifferential) <= 1.0e-6) {
        return 0.0;
    }
    const float cosineAzimuth = cos(faultAzimuthRadians);
    const float sineAzimuth = sin(faultAzimuthRadians);
    const float alongStrikeMeters = domainHorizontalMeters.x * cosineAzimuth + domainHorizontalMeters.y * sineAzimuth;
    const float acrossFaultMeters = -domainHorizontalMeters.x * sineAzimuth + domainHorizontalMeters.y * cosineAzimuth;
    const float curveOffsetMeters =
        evaluateSimplexFractalNoise2D(float2(alongStrikeMeters * 0.00022, 3.1), 2u, seedSalt ^ 0x4E29Au) *
        faultCurveAmplitudeMeters;
    const float signedOffsetMeters = acrossFaultMeters - curveOffsetMeters;
    const float stepTransition = smoothstep(-320.0, 320.0, signedOffsetMeters);
    return (stepTransition - 0.5) * (faultThrowMeters + signedOffsetMeters * blockTiltDifferential);
}

float evaluateObliqueStrikeHardnessBand(float2 domainHorizontalMeters, float bandWaveNumber, uint seedSalt) {
    const float2 warpMeters = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00022 + float2(1.9, -2.7), seedSalt ^ 0x3C71u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00022 + float2(-3.2, 2.4), seedSalt ^ 0x91D3u).x) *
                              520.0;
    const float2 warpedMeters = domainHorizontalMeters + warpMeters;
    const float strikeCoordinate = (warpedMeters.x * 0.90 + warpedMeters.y * 0.43) * max(bandWaveNumber, 0.0002);
    const float primaryBand =
        evaluateSimplexNoiseWithGradient2D(float2(strikeCoordinate, warpedMeters.y * 0.00016), seedSalt ^ 0x55A7u).x;
    const float secondaryBand =
        evaluateSimplexNoiseWithGradient2D(float2(strikeCoordinate * 1.85 + 3.7, warpedMeters.x * 0.00020),
                                           seedSalt ^ 0x77B9u)
            .x;
    return saturate(0.5 + 0.44 * primaryBand + 0.14 * secondaryBand);
}

// Preset 4: Broad sinuous terraced alluvial basin with crisp stepped fluvial terraces, calm dendritic branching
// flanking uplands (zero lumpy bumps or swirly warp), organic variable-width/depth asymmetric meanders with steeper
// outer cut-banks & gently sloping inner point bars (zero horizontal inflection creases!), physically plugged
// cutoff-loop lake (deep water in middle, dry alluvial plugs at both ends), and a solid lobate delta plain dissected
// by a staggered 1 -> 2 -> 4 -> 8 hierarchical branching distributary network.
void evaluateSinuousBasinTroughSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                       out float elevationMetersOut, out float initialAlluvialMetersOut,
                                       out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float upliftAmplitudeMeters = uniforms.tectonicBaseSlopeAndAmplitude.w;
    const float channelWidthMeters = max(uniforms.tectonicTiltAndTrough.y, 400.0);
    const float meanderAmplitudeMeters = uniforms.tectonicTiltAndTrough.z;
    const float shelfTransitionSouth = uniforms.coastalShelfAndPromontory.x;
    const float shelfDropDepthMeters = uniforms.coastalShelfAndPromontory.y;
    const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;
    const float gradeSlope = uniforms.duneWavelengthAndWaterDatum.z;

    const float axisEastMeters =
        evaluateSinuousTroughAxisEastMeters(domainHorizontalMeters.y, meanderAmplitudeMeters, seedSalt);
    const float signedLateralMeters = domainHorizontalMeters.x - axisEastMeters;
    const float lateralDistanceMeters = abs(signedLateralMeters);
    const float basinOpenFactor =
        smoothstep(shelfTransitionSouth - 1080.0, shelfTransitionSouth + 920.0, domainHorizontalMeters.y);
    const float effectiveHalfWidthMeters = channelWidthMeters * lerp(0.64, 2.15, basinOpenFactor);
    const float normalizedBankDistance = lateralDistanceMeters / max(effectiveHalfWidthMeters, 200.0);

    const float waterGradeMeters = evaluateSmoothHydraulicGradeMeters(
        domainHorizontalMeters, waterDatumMeters, gradeSlope, shelfTransitionSouth, channelWidthMeters,
        meanderAmplitudeMeters, seedSalt);

    // 1. Crisp stepped paired fluvial terraces with generous wide flat floodplain floor (room for bold meanders + oxbow!).
    const float bankWarp =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00018 + float2(1.7, -2.9), 2u, seedSalt ^ 0x33A1u) *
        0.12;
    const float warpedBankDistance = normalizedBankDistance + bankWarp * smoothstep(0.55, 0.96, normalizedBankDistance);
    const float firstTerraceRise = smoothstep(0.72, 0.85, warpedBankDistance) * 32.0 * (1.0 - basinOpenFactor * 0.94);
    const float secondTerraceRise = smoothstep(1.06, 1.19, warpedBankDistance) * 38.0 * (1.0 - basinOpenFactor * 0.92);

    // Dissected upland valley flanks with clean broad dendritic branching valleys (low warp -> zero swirly worm noise!).
    const float flankSlopeProgress = saturate((warpedBankDistance - 1.06) / 1.38);
    const float outerRimTaper =
        1.0 - smoothstep(4250.0, 4980.0, max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y))) * 0.24;
    const float baseFlankRise =
        evaluateSafeMesoNonNegativePower(flankSlopeProgress, 1.14) * upliftAmplitudeMeters *
        (1.0 - basinOpenFactor * 0.88) * outerRimTaper;
    const float3 flankCatchmentField = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00038, 4u, 2.00, 0.48, 0.26, 0.56, 0.10, 0.40, seedSalt ^ 0x519Bu);
    const float flankDissectionMask = smoothstep(1.08, 1.44, warpedBankDistance) * (1.0 - basinOpenFactor * 0.88);
    const float flankTopographyMeters = (flankCatchmentField.x - 0.46) * 148.0 * flankDissectionMask;

    const float floodplainMeters = waterGradeMeters + 11.2;

    // 2. Organic variable-width/depth meandering trunk channel with C2-smooth outer cut-bank vs inner point-bar asymmetry
    //    (broad curvature transition eliminates ALL horizontal inflection creases across the floodplain!).
    float trunkCenterEast = 0.0;
    float signedCurvature = 0.0;
    float trunkHalfWidth = 115.0;
    float thalwegDepthFactor = 1.0;
    evaluateAlluvialTrunkGeometry(domainHorizontalMeters.y, shelfTransitionSouth, meanderAmplitudeMeters, seedSalt,
                                  trunkCenterEast, signedCurvature, trunkHalfWidth, thalwegDepthFactor);

    const float signedOffsetFromTrunk = domainHorizontalMeters.x - trunkCenterEast;
    const float trunkDistanceMeters = abs(signedOffsetFromTrunk);
    const float normalizedSignedOffset = clamp(signedOffsetFromTrunk / max(trunkHalfWidth * 1.4, 120.0), -1.0, 1.0);
    const float smoothBendCurvature = clamp(signedCurvature * 1400.0, -1.0, 1.0);
    const float outerBankWeight = smoothstep(-0.75, 0.75, -normalizedSignedOffset * smoothBendCurvature);
    const float innerEdgeRatio = lerp(0.48, 0.72, outerBankWeight);
    const float outerEdgeRatio = lerp(1.54, 1.05, outerBankWeight);
    const float trunkDeltaHeadSouth = shelfTransitionSouth - 240.0;
    const float trunkEndFade =
        1.0 - smoothstep(trunkDeltaHeadSouth - 120.0, trunkDeltaHeadSouth + 220.0, domainHorizontalMeters.y);
    const float trunkChannelProfile =
        (1.0 - smoothstep(trunkHalfWidth * innerEdgeRatio, trunkHalfWidth * outerEdgeRatio, trunkDistanceMeters)) *
        trunkEndFade;
    const float trunkCarveMeters = trunkChannelProfile * 27.5 * thalwegDepthFactor;

    const float pointBarScroll =
        (1.0 - outerBankWeight) * smoothstep(trunkHalfWidth * 1.05, trunkHalfWidth * 1.55, trunkDistanceMeters) *
        (1.0 - smoothstep(trunkHalfWidth * 2.15, trunkHalfWidth * 3.10, trunkDistanceMeters)) *
        sin(trunkDistanceMeters * 0.036) * 0.85 * abs(smoothBendCurvature) * (1.0 - basinOpenFactor);
    const float overbankDistanceRatio = (trunkDistanceMeters - trunkHalfWidth * 1.70) / 210.0;
    const float broadOverbankMeters =
        outerBankWeight * exp(-(overbankDistanceRatio * overbankDistanceRatio)) * 2.4 *
        abs(smoothBendCurvature) * (1.0 - basinOpenFactor * 0.72);

    // 3. Physically accurate abandoned cutoff-loop lake: sits squarely inside the wide flat floodplain (100% clear of
    //    terrace risers!), with DEEP open water in the middle 65% of the C-arc and DRY silted-up alluvial plugs at ends!
    const float oxbowAnchorSouth = -1420.0;
    const float trunkEastAtOxbow = evaluateOrganicTrunkCenterEastMeters(oxbowAnchorSouth, shelfTransitionSouth,
                                                                        meanderAmplitudeMeters, seedSalt);
    const float2 oxbowCenterMeters = float2(trunkEastAtOxbow - 155.0, oxbowAnchorSouth);
    float oxbowWaterCarveMeters = 0.0;
    float oxbowDryPlugDepressionMeters = 0.0;
    evaluateCutoffLoopOxbowProfile(domainHorizontalMeters, oxbowCenterMeters, -1.0, seedSalt, oxbowWaterCarveMeters,
                                   oxbowDryPlugDepressionMeters);
    const float oxbowTerraceClearance =
        1.0 - (1.0 - smoothstep(420.0, 720.0, length(domainHorizontalMeters - oxbowCenterMeters)));
    const float awayFromTrunkGate = smoothstep(trunkHalfWidth * 1.02, trunkHalfWidth * 1.48, trunkDistanceMeters);
    const float finalOxbowCarveMeters =
        max(oxbowWaterCarveMeters * awayFromTrunkGate, oxbowDryPlugDepressionMeters * awayFromTrunkGate);

    // 4. Broad solid lobate alluvial delta plain dissected cleanly by staggered 1 -> 2 -> 4 -> 8 branching channels!
    const float deltaHeadEast = evaluateOrganicTrunkCenterEastMeters(trunkDeltaHeadSouth, shelfTransitionSouth,
                                                                     meanderAmplitudeMeters, seedSalt);
    const float2 deltaHeadMeters = float2(deltaHeadEast, trunkDeltaHeadSouth);
    float distributaryCarve = 0.0;
    float solidDeltaPlainMask = 0.0;
    evaluateHierarchicalDistributaryNetwork(domainHorizontalMeters, deltaHeadMeters, seedSalt, distributaryCarve,
                                            solidDeltaPlainMask);

    const float receivingDrop =
        smoothstep(shelfTransitionSouth - 420.0, shelfTransitionSouth + 1320.0, domainHorizontalMeters.y) *
        shelfDropDepthMeters;
    const float deltaPlainLift =
        solidDeltaPlainMask *
        smoothstep(shelfTransitionSouth - 440.0, shelfTransitionSouth + 620.0, domainHorizontalMeters.y) *
        (shelfDropDepthMeters - 4.4);

    const float totalChannelCarveMeters = max(max(trunkCarveMeters, finalOxbowCarveMeters), distributaryCarve * 27.5);
    elevationMetersOut = max(floodplainMeters + firstTerraceRise * oxbowTerraceClearance + secondTerraceRise +
                                 baseFlankRise + flankTopographyMeters + broadOverbankMeters + pointBarScroll -
                                 receivingDrop + deltaPlainLift - totalChannelCarveMeters,
                             32.0);
    initialAlluvialMetersOut =
        saturate((1.0 - smoothstep(0.64, 0.96, warpedBankDistance)) + solidDeltaPlainMask * 0.94) * 18.0;
    structuralSharpnessOut = smoothstep(0.68, 1.15, warpedBankDistance) * (1.0 - basinOpenFactor * 0.82);
}
