// Shared tectonic fault-throw, smooth longitudinal hydraulic grade, and Preset 4 (Alluvial Valley & Multi-Distributary
// Delta) structural relief primitives. Strictly physical-geometric names, strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

float evaluateSinuousTroughAxisEastMeters(float southMeters, float meanderAmplitudeMeters, uint seedSalt) {
    if (meanderAmplitudeMeters <= 1.0) {
        return 0.0;
    }
    const float primarySweep =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.000165, 1.37), seedSalt ^ 0x1A4B3u).x;
    const float secondarySweep =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00041 + 2.9, -1.85), seedSalt ^ 0x6F91Du).x;
    return (primarySweep * 0.76 + secondarySweep * 0.24) * meanderAmplitudeMeters;
}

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
        1.0 - smoothstep(axialTroughChannelWidthMeters * 0.48, axialTroughChannelWidthMeters * 0.80,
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

// Helper for smooth carving of a sinuous branching distributary channel starting seamlessly from a fork point.
float evaluateBranchingChannelCarve(float2 domainHorizontalMeters, float2 forkOriginMeters, float targetHeadingEastPerSouth,
                                    float curvatureMeters, float halfWidthMeters, float maxReachMeters, uint seedSalt) {
    const float downstreamMeters = domainHorizontalMeters.y - forkOriginMeters.y;
    if (downstreamMeters < -160.0 || downstreamMeters > maxReachMeters + 450.0) {
        return 0.0;
    }
    const float clampedDownstream = max(downstreamMeters, 0.0);
    const float organicBend =
        evaluateSimplexNoiseWithGradient2D(float2(clampedDownstream * 0.00055, 2.7), seedSalt).x * curvatureMeters *
        smoothstep(0.0, 950.0, clampedDownstream);
    const float expectedEastMeters = forkOriginMeters.x + clampedDownstream * targetHeadingEastPerSouth + organicBend;
    const float distanceMeters = abs(domainHorizontalMeters.x - expectedEastMeters);
    const float startGate = smoothstep(-260.0, 40.0, downstreamMeters);
    const float endGate = 1.0 - smoothstep(maxReachMeters - 250.0, maxReachMeters + 350.0, downstreamMeters);
    const float widenedHalfWidth = halfWidthMeters * lerp(0.95, 1.52, saturate(clampedDownstream / max(maxReachMeters, 1.0)));
    return (1.0 - smoothstep(widenedHalfWidth * 0.56, widenedHalfWidth * 1.28, distanceMeters)) * startGate * endGate;
}

// Preset 4: Broad sinuous terraced alluvial basin with hydraulically incised dendritic tributary valleys on uplifted
// flanks, unbroken meandering trunk channel + natural oxbow & mid-channel braid, and a wide lobate multi-distributary
// alluvial delta seamlessly entering a calm southern receiving water basin.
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
        smoothstep(shelfTransitionSouth - 1050.0, shelfTransitionSouth + 950.0, domainHorizontalMeters.y);
    const float effectiveHalfWidthMeters = channelWidthMeters * lerp(0.54, 2.05, basinOpenFactor);
    const float normalizedBankDistance = lateralDistanceMeters / max(effectiveHalfWidthMeters, 200.0);

    const float waterGradeMeters = evaluateSmoothHydraulicGradeMeters(
        domainHorizontalMeters, waterDatumMeters, gradeSlope, shelfTransitionSouth, channelWidthMeters,
        meanderAmplitudeMeters, seedSalt);

    // Organic sinuous terrace scarps (warped bank distance so terraces curve naturally, never ruler-straight!).
    const float bankWarp =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00048 + float2(1.7, -2.9), 3u, seedSalt ^ 0x33A1u) * 0.22;
    const float warpedBankDistance = normalizedBankDistance + bankWarp * smoothstep(0.45, 0.95, normalizedBankDistance);
    const float firstTerraceRise = smoothstep(0.58, 0.78, warpedBankDistance) * 26.0 * (1.0 - basinOpenFactor * 0.92);
    const float secondTerraceRise = smoothstep(0.95, 1.15, warpedBankDistance) * 32.0 * (1.0 - basinOpenFactor * 0.90);

    // Smoothly sloping dissected valley flanks feeding large multi-order branching dendritic tributaries into the basin.
    const float flankSlopeProgress = saturate((warpedBankDistance - 0.78) / 1.48);
    const float outerRimTaper =
        1.0 - smoothstep(4200.0, 4980.0, max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y))) * 0.28;
    const float baseFlankRise = pow(flankSlopeProgress, 1.18) * upliftAmplitudeMeters * (1.0 - basinOpenFactor * 0.88) *
                                outerRimTaper;

    // Multi-order broad branching catchment valleys & interfluve ridges on valley flanks (seeds crisp hydraulic erosion!).
    const float3 flankCatchmentField = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters, 0.00042, 4u, 2.02, 0.50, 0.22, 0.65, 0.35, 0.45, seedSalt ^ 0x519Bu);
    const float flankDissectionMask = smoothstep(0.75, 1.25, warpedBankDistance) * (1.0 - basinOpenFactor * 0.86);
    const float flankTopographyMeters = (flankCatchmentField.x - 0.48) * 145.0 * flankDissectionMask;

    // Dry terraced alluvial floodplain strictly +10.5 m above smooth hydraulic grade.
    const float floodplainMeters = waterGradeMeters + 10.5;

    // Unbroken sweeping meandering trunk channel flowing continuously from north edge right out through the delta tip!
    const float meanderPhase =
        domainHorizontalMeters.y * 0.00132 +
        evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00024, 3.1), seedSalt ^ 0x2291u).x * 1.55;
    const float meanderEnvelope = lerp(490.0, 140.0, smoothstep(shelfTransitionSouth - 900.0, shelfTransitionSouth + 1600.0,
                                                                domainHorizontalMeters.y));
    const float trunkCenterEast = axisEastMeters + sin(meanderPhase) * meanderEnvelope;
    const float trunkDistanceMeters = abs(domainHorizontalMeters.x - trunkCenterEast);
    const float trunkHalfWidth = lerp(115.0, 155.0, smoothstep(-3800.0, 1400.0, domainHorizontalMeters.y));
    const float trunkEndFade =
        1.0 - smoothstep(shelfTransitionSouth + 2450.0, shelfTransitionSouth + 3150.0, domainHorizontalMeters.y);
    const float trunkChannelMask =
        (1.0 - smoothstep(trunkHalfWidth * 0.55, trunkHalfWidth * 1.28, trunkDistanceMeters)) * trunkEndFade;
    // Gentle wide natural overbank levee slopes (broad 240 m shoulders, zero pinched tubes!).
    const float broadOverbankMeters =
        exp(-pow((trunkDistanceMeters - trunkHalfWidth * 1.95) / 210.0, 2.0)) * 3.6 *
        (1.0 - basinOpenFactor * 0.65);

    // One natural abandoned oxbow meander scar on the upper-middle western floodplain + one gentle split braid bar.
    const float2 oxbowCenterMeters = float2(axisEastMeters - 520.0, -1450.0);
    const float2 oxbowOffset = domainHorizontalMeters - oxbowCenterMeters;
    const float oxbowRingDistance = abs(length(oxbowOffset) - 360.0);
    const float oxbowArcMask = smoothstep(-0.35, 0.25, -oxbowOffset.x / max(length(oxbowOffset), 1.0));
    const float oxbowChannelMask = (1.0 - smoothstep(42.0, 96.0, oxbowRingDistance)) * oxbowArcMask * 0.88;

    // Lobate fan-shaped multi-distributary alluvial delta with 4 smoothly forking water-filled distributary branches!
    const float apexSouth = shelfTransitionSouth - 120.0;
    const float apexEast =
        evaluateSinuousTroughAxisEastMeters(apexSouth, meanderAmplitudeMeters, seedSalt) +
        sin(apexSouth * 0.00132 +
            evaluateSimplexNoiseWithGradient2D(float2(apexSouth * 0.00024, 3.1), seedSalt ^ 0x2291u).x * 1.55) *
            lerp(490.0, 140.0, smoothstep(shelfTransitionSouth - 900.0, shelfTransitionSouth + 1600.0, apexSouth));
    const float2 deltaApexMeters = float2(apexEast, apexSouth);
    const float2 deltaOffset = domainHorizontalMeters - deltaApexMeters;
    const float deltaRadius = length(deltaOffset);
    const float deltaAngle = atan2(deltaOffset.x, max(deltaOffset.y, 1.0));
    const float deltaSector =
        (1.0 - smoothstep(0.78, 1.38, abs(deltaAngle))) * smoothstep(-350.0, 380.0, deltaOffset.y);
    const float deltaLobeEdge =
        2850.0 + evaluateSimplexFractalNoise2D(float2(deltaAngle * 2.4, 1.7), 3u, seedSalt ^ 0x71F5u) * 580.0;
    const float receivingDrop =
        smoothstep(shelfTransitionSouth - 380.0, shelfTransitionSouth + 1350.0, domainHorizontalMeters.y) *
        shelfDropDepthMeters;
    const float deltaPlainLift =
        deltaSector * (1.0 - smoothstep(deltaLobeEdge * 0.62, deltaLobeEdge, deltaRadius)) *
        smoothstep(shelfTransitionSouth - 380.0, shelfTransitionSouth + 650.0, domainHorizontalMeters.y) *
        (shelfDropDepthMeters - 5.5);

    // 4 branching distributaries forking seamlessly right out of the trunk channel (100% continuous unbroken water!).
    const float westOuterBranch = evaluateBranchingChannelCarve(
        domainHorizontalMeters, deltaApexMeters + float2(-10.0, -40.0), -0.78, 220.0, 118.0, 3050.0, seedSalt ^ 0x81A1u);
    const float westInnerBranch = evaluateBranchingChannelCarve(
        domainHorizontalMeters, deltaApexMeters + float2(-5.0, 80.0), -0.34, 180.0, 128.0, 3200.0, seedSalt ^ 0x92B3u);
    const float eastInnerBranch = evaluateBranchingChannelCarve(
        domainHorizontalMeters, deltaApexMeters + float2(10.0, 40.0), 0.36, 195.0, 124.0, 3150.0, seedSalt ^ 0xA3C5u);
    const float eastOuterBranch = evaluateBranchingChannelCarve(
        domainHorizontalMeters, deltaApexMeters + float2(20.0, 180.0), 0.80, 210.0, 108.0, 2900.0, seedSalt ^ 0xB4D7u);
    const float apexBasinPool =
        (1.0 - smoothstep(130.0, 340.0, length(domainHorizontalMeters - (deltaApexMeters + float2(0.0, 120.0)))));
    const float combinedChannelCarve =
        max(max(max(trunkChannelMask, oxbowChannelMask), apexBasinPool),
            max(max(westOuterBranch, westInnerBranch), max(eastInnerBranch, eastOuterBranch))) *
        28.5;

    elevationMetersOut = max(floodplainMeters + firstTerraceRise + secondTerraceRise + baseFlankRise +
                                 flankTopographyMeters + broadOverbankMeters - receivingDrop + deltaPlainLift -
                                 combinedChannelCarve,
                             32.0);
    initialAlluvialMetersOut =
        saturate((1.0 - smoothstep(0.55, 0.92, warpedBankDistance)) + deltaSector * 0.92) * 18.0;
    structuralSharpnessOut = smoothstep(0.76, 1.24, warpedBankDistance) * (1.0 - basinOpenFactor * 0.82);
}
