// Organic asymmetric meandering trunk channel, correctly plugged cutoff-loop basin, and staggered hierarchical
// 1 -> 2 -> 4 -> 8 bifurcating distributary network dissecting a broad solid low-lying lobate alluvial delta plain
// with EVERY terminal outlet opening wide into deep bay water (ZERO closed U-loops, ZERO circular hub, <= 250 lines).
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

float evaluateSinuousTroughAxisEastMeters(float southMeters, float meanderAmplitudeMeters, uint seedSalt) {
    if (meanderAmplitudeMeters <= 1.0) {
        return 0.0;
    }
    const float primarySweep =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.000155, 1.37), seedSalt ^ 0x1A4B3u).x;
    const float secondarySweep =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00036 + 2.9, -1.85), seedSalt ^ 0x6F91Du).x;
    return (primarySweep * 0.78 + secondarySweep * 0.22) * meanderAmplitudeMeters;
}

// Non-periodic Kinoshita-skewed asymmetric meander centerline East coordinate (varying bend radii & amplitudes).
float evaluateOrganicTrunkCenterEastMeters(float southMeters, float shelfTransitionSouth, float meanderAmplitudeMeters,
                                           uint seedSalt) {
    const float axisEastMeters = evaluateSinuousTroughAxisEastMeters(southMeters, meanderAmplitudeMeters, seedSalt);
    const float deltaStraighten = smoothstep(shelfTransitionSouth - 920.0, shelfTransitionSouth + 420.0, southMeters);
    const float phaseWarpPrimary =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00021, 3.1), seedSalt ^ 0x2291u).x * 1.35;
    const float phaseWarpSecondary =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00036 + 4.7, -2.4), seedSalt ^ 0x5C83u).x * 1.05;

    const float broadPhase = southMeters * 0.00084 + phaseWarpPrimary;
    const float skewedBroadWave = sin(broadPhase + 0.32 * cos(broadPhase));
    const float tighterPhase = southMeters * 0.00164 + phaseWarpSecondary + 1.15;
    const float tighterHarmonic = sin(tighterPhase - 0.24 * sin(tighterPhase));
    const float irregularSwing =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00044 - 1.9, 5.2), seedSalt ^ 0x89D5u).x;

    const float amplitudeEnvelope =
        lerp(1.0, 0.12, deltaStraighten) *
        lerp(0.70, 1.22, saturate(0.5 + 0.5 * evaluateSimplexNoiseWithGradient2D(
                                                  float2(southMeters * 0.00025 + 2.2, -3.7), seedSalt ^ 0x3A7Bu)
                                                    .x));
    const float totalSwingMeters = (skewedBroadWave * 400.0 + tighterHarmonic * 175.0 + irregularSwing * 145.0) *
                                   amplitudeEnvelope;
    return axisEastMeters + totalSwingMeters;
}

// Evaluates trunk centerline, smooth bend curvature, variable channel width, and variable thalweg depth.
void evaluateAlluvialTrunkGeometry(float southMeters, float shelfTransitionSouth, float meanderAmplitudeMeters,
                                   uint seedSalt, out float trunkCenterEastOut, out float signedCurvatureOut,
                                   out float trunkHalfWidthMetersOut, out float thalwegDepthFactorOut) {
    const float stepMeters = 220.0;
    const float centerNow =
        evaluateOrganicTrunkCenterEastMeters(southMeters, shelfTransitionSouth, meanderAmplitudeMeters, seedSalt);
    const float centerNorth = evaluateOrganicTrunkCenterEastMeters(southMeters - stepMeters, shelfTransitionSouth,
                                                                   meanderAmplitudeMeters, seedSalt);
    const float centerSouth = evaluateOrganicTrunkCenterEastMeters(southMeters + stepMeters, shelfTransitionSouth,
                                                                   meanderAmplitudeMeters, seedSalt);

    const float secondDerivative = (centerNorth + centerSouth - 2.0 * centerNow) / (stepMeters * stepMeters);
    const float bendTightness = saturate(abs(secondDerivative) * 1150.0);
    const float reachWidthNoise =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00046 + 1.4, -4.1), seedSalt ^ 0x71E9u).x * 0.5 + 0.5;
    const float downstreamWidening = lerp(0.84, 1.24, smoothstep(-4200.0, 900.0, southMeters));

    const float baseHalfWidthMeters =
        lerp(154.0, 88.0, bendTightness * 0.68) * lerp(0.76, 1.32, reachWidthNoise) * downstreamWidening;
    trunkCenterEastOut = centerNow;
    signedCurvatureOut = secondDerivative;
    trunkHalfWidthMetersOut = clamp(baseHalfWidthMeters, 68.0, 210.0);
    thalwegDepthFactorOut = lerp(0.88, 1.22, bendTightness);
}

// Smooth curved distributary branch connecting exact start -> end points (seamless Y-bifurcation, ZERO circular hub!).
// Terminal outlets extend cleanly beyond the outer delta shoreline so EVERY channel opens wide into the open bay!
void accumulateDistributaryBranch(float2 domainHorizontalMeters, float2 startMeters, float2 endMeters,
                                  float lateralArcMeters, float startHalfWidthMeters, float endHalfWidthMeters,
                                  float depthWeight, uint seedSalt, inout float maximumChannelCarve) {
    const float2 deltaAxis = endMeters - startMeters;
    const float segmentLength = max(length(deltaAxis), 1.0);
    const float2 tangentUnit = deltaAxis / segmentLength;
    const float2 normalUnit = float2(-tangentUnit.y, tangentUnit.x);

    const float2 relativeMeters = domainHorizontalMeters - startMeters;
    const float alongMeters = dot(relativeMeters, tangentUnit);
    const float progress = saturate(alongMeters / segmentLength);
    const float smoothBend = sin(progress * 3.14159265) * lateralArcMeters +
                             sin(progress * 6.28318530) * lateralArcMeters * 0.22;
    const float organicMeander =
        evaluateSimplexNoiseWithGradient2D(float2(progress * 2.2 + 1.3, 2.7), seedSalt).x *
        min(segmentLength * 0.075, 95.0) * sin(progress * 3.14159265);
    const float signedLateralMeters = dot(relativeMeters, normalUnit) - smoothBend - organicMeander;
    const float endOvershootMeters =
        (alongMeters < 0.0) ? (-alongMeters) : max(alongMeters - segmentLength, 0.0);
    const float distanceMeters = sqrt(signedLateralMeters * signedLateralMeters +
                                      endOvershootMeters * endOvershootMeters);

    const float halfWidthMeters = lerp(startHalfWidthMeters, endHalfWidthMeters, progress);
    const float channelProfile =
        (1.0 - smoothstep(halfWidthMeters * 0.48, halfWidthMeters * 1.18, distanceMeters)) * depthWeight;
    maximumChannelCarve = max(maximumChannelCarve, channelProfile);
}

// Evaluates staggered asymmetric 1 -> 2 -> 4 -> 8 hierarchical branching distributary channels dissecting ONE broad
// continuous low-lying lobate alluvial delta plain into natural irregular delta islands (ZERO closed U-loops!).
void evaluateHierarchicalDistributaryNetwork(float2 domainHorizontalMeters, float2 deltaHeadMeters, uint seedSalt,
                                             out float distributaryCarveOut, out float solidDeltaPlainMaskOut) {
    float maximumChannelCarve = 0.0;

    // Level 1 (1 -> 2): asymmetric primary bifurcation right at delta head (West forks early, East runs farther).
    const float2 forkWestPrimary = deltaHeadMeters + float2(-600.0, 760.0);
    const float2 forkEastPrimary = deltaHeadMeters + float2(500.0, 1180.0);
    accumulateDistributaryBranch(domainHorizontalMeters, deltaHeadMeters, forkWestPrimary, -95.0, 108.0, 84.0, 1.00,
                                 seedSalt ^ 0x1101u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, deltaHeadMeters, forkEastPrimary, 85.0, 122.0, 96.0, 1.04,
                                 seedSalt ^ 0x1203u, maximumChannelCarve);

    // Level 2 (2 -> 4): staggered downstream bifurcations with unequal widths.
    const float2 forkFarWest = forkWestPrimary + float2(-880.0, 760.0);
    const float2 forkWestCenter = forkWestPrimary + float2(-80.0, 1060.0);
    const float2 forkEastCenter = forkEastPrimary + float2(-240.0, 920.0);
    const float2 forkFarEast = forkEastPrimary + float2(860.0, 640.0);

    accumulateDistributaryBranch(domainHorizontalMeters, forkWestPrimary, forkFarWest, -85.0, 70.0, 56.0, 0.94,
                                 seedSalt ^ 0x2105u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkWestPrimary, forkWestCenter, 75.0, 80.0, 66.0, 0.98,
                                 seedSalt ^ 0x2207u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkEastPrimary, forkEastCenter, -70.0, 86.0, 70.0, 1.00,
                                 seedSalt ^ 0x2309u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkEastPrimary, forkFarEast, 95.0, 72.0, 56.0, 0.92,
                                 seedSalt ^ 0x240Bu, maximumChannelCarve);

    // Level 3 (4 -> 8): ALL 8 terminal outlets extend far beyond the ~2,650 m delta fan shoreline and flare open into
    // deep bay water so ZERO channels ever cap off or form closed loops!
    accumulateDistributaryBranch(domainHorizontalMeters, forkFarWest, forkFarWest + float2(-1480.0, 860.0), -80.0,
                                 50.0, 96.0, 0.92, seedSalt ^ 0x310Du, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkFarWest, forkFarWest + float2(-380.0, 1540.0), 70.0,
                                 56.0, 108.0, 0.94, seedSalt ^ 0x320Fu, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkWestCenter, forkWestCenter + float2(-580.0, 1680.0), -85.0,
                                 62.0, 118.0, 0.98, seedSalt ^ 0x3311u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkWestCenter, forkWestCenter + float2(360.0, 1580.0), 60.0,
                                 42.0, 86.0, 0.90, seedSalt ^ 0x3413u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkEastCenter, forkEastCenter + float2(-380.0, 1640.0), -65.0,
                                 56.0, 112.0, 0.96, seedSalt ^ 0x3515u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkEastCenter, forkEastCenter + float2(580.0, 1580.0), 90.0,
                                 66.0, 124.0, 1.00, seedSalt ^ 0x3617u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkFarEast, forkFarEast + float2(260.0, 1580.0), -60.0,
                                 52.0, 102.0, 0.92, seedSalt ^ 0x3719u, maximumChannelCarve);
    accumulateDistributaryBranch(domainHorizontalMeters, forkFarEast, forkFarEast + float2(1460.0, 620.0), 65.0,
                                 48.0, 96.0, 0.92, seedSalt ^ 0x381Bu, maximumChannelCarve);

    // Broad, continuous, low-lying arcuate-lobate alluvial delta plain filling ALL inter-distributary island spaces
    // cleanly (+5..7 m above sea level) and tapering organically into shallow prodelta bars along its seaward front!
    const float2 fanOffset = domainHorizontalMeters - (deltaHeadMeters + float2(0.0, -240.0));
    const float fanAngle = atan2(fanOffset.x, max(fanOffset.y, 1.0));
    const float fanRadius = length(fanOffset * float2(0.84, 1.0));
    const float organicCoastEdgeMeters =
        2620.0 + evaluateSimplexFractalNoise2D(float2(fanAngle * 2.4 + 0.8, 1.9), 3u, seedSalt ^ 0x71F5u) * 560.0 +
        evaluateSimplexNoiseWithGradient2D(float2(fanAngle * 5.2 - 1.3, 3.1), seedSalt ^ 0x94D3u).x * 240.0 +
        cos(fanAngle * 1.35 - 0.25) * 280.0;
    const float fanSectorMask =
        (1.0 - smoothstep(0.96, 1.44, abs(fanAngle))) * smoothstep(-320.0, 320.0, fanOffset.y);
    const float broadDeltaFan =
        fanSectorMask * (1.0 - smoothstep(organicCoastEdgeMeters * 0.78, organicCoastEdgeMeters, fanRadius));

    distributaryCarveOut = saturate(maximumChannelCarve);
    solidDeltaPlainMaskOut = saturate(broadDeltaFan);
}

// Physically authentic cutoff-loop basin: DEEP open standing water strictly in the MIDDLE of the C-shaped abandoned
// meander arc, while BOTH cutoff ends adjacent to the active channel are silted-up DRY alluvial plug bars!
void evaluateCutoffLoopOxbowProfile(float2 domainHorizontalMeters, float2 loopCenterMeters, float facingSignEast,
                                    uint seedSalt, out float deepWaterCarveMetersOut,
                                    out float dryPlugDepressionMetersOut) {
    const float2 localOffset = domainHorizontalMeters - loopCenterMeters;
    const float2 organicWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0014 + float2(1.7, -2.3), seedSalt ^ 0x62A1u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0014 + float2(-2.9, 1.5), seedSalt ^ 0x74C3u).x) *
                               28.0;
    const float2 warpedOffset = localOffset + organicWarp;
    const float2 ellipticalOffset = float2(warpedOffset.x * facingSignEast, warpedOffset.y / 1.15);
    const float arcRadiusMeters = length(ellipticalOffset);
    const float ringDistanceMeters = abs(arcRadiusMeters - 375.0);
    const float apexAngleRadians = atan2(ellipticalOffset.y, max(ellipticalOffset.x, -4000.0));
    const float absoluteAngle = abs(apexAngleRadians);

    const float middleWaterArc = 1.0 - smoothstep(0.96, 1.32, absoluteAngle);
    const float outerSteepness = (arcRadiusMeters > 375.0) ? 0.84 : 1.10;
    const float waterCrossSection =
        1.0 - smoothstep(62.0 * outerSteepness, 126.0 * outerSteepness, ringDistanceMeters);
    deepWaterCarveMetersOut = middleWaterArc * waterCrossSection * 30.0;

    // Silted-up dry alluvial plug bars at BOTH ends (recessed only 4.0 m below the +11.2 m floodplain -> +7.2 m DRY!).
    const float plugEndArc = smoothstep(1.06, 1.38, absoluteAngle) * (1.0 - smoothstep(1.68, 2.08, absoluteAngle));
    const float plugCrossSection = 1.0 - smoothstep(54.0, 124.0, ringDistanceMeters);
    dryPlugDepressionMetersOut = plugEndArc * plugCrossSection * 4.0;
}
