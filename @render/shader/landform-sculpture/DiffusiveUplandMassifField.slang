// Regime 1: Broad diffusively eroded upland massif — sweeping walkable rounded ridgeways (old-orogen upland scale)
// dissected on every flank by bold branching 150-600 m dendritic creek valleys, sculpted concave-amphitheater
// headwalls, and organic rounded interfluve spurs while keeping broad upper ridge crowns and lowland valley floors
// calm and goosebump-free. Strictly physical-geometric mechanisms — zero named entities.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateSmoothConcaveHeadwaterCutMeters(float2 warpedMeters, float2 headStartMeters, float2 mouthEndMeters,
                                              float lateralArcMeters, float headHalfWidthMeters,
                                              float mouthHalfWidthMeters, float headFadeLengthMeters,
                                              float maximumIncisionDepthMeters, out float incisionStrengthOut) {
    const float2 axisVector = mouthEndMeters - headStartMeters;
    const float troughLengthMeters = max(length(axisVector), 1.0);
    const float2 tangentUnit = axisVector / troughLengthMeters;
    const float2 normalUnit = float2(-tangentUnit.y, tangentUnit.x);

    const float2 relativeMeters = warpedMeters - headStartMeters;
    const float alongMeters = dot(relativeMeters, tangentUnit);
    const float clampedFraction = saturate(alongMeters / troughLengthMeters);
    const float lateralCurveMeters = lateralArcMeters * sin(clampedFraction * 3.14159265);
    const float signedLateralMeters = dot(relativeMeters, normalUnit) - lateralCurveMeters;

    const float activeHalfWidthMeters =
        lerp(headHalfWidthMeters, mouthHalfWidthMeters, smoothstep(0.0, 1.0, clampedFraction));
    const float organicWidthModulation =
        1.0 + 0.16 * evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00095 + headStartMeters * 0.0007, 18401u).x;
    const float effectiveHalfWidthMeters = max(activeHalfWidthMeters * organicWidthModulation, 130.0);

    const float lateralRatio = signedLateralMeters / effectiveHalfWidthMeters;
    const float concaveCrossProfile = exp(-0.5 * lateralRatio * lateralRatio * 1.55);

    const float headOnset = smoothstep(-headFadeLengthMeters * 0.60, headFadeLengthMeters, alongMeters);
    const float mouthFade = 1.0 - smoothstep(0.76, 1.06, alongMeters / troughLengthMeters);
    const float longitudinalEnvelope = headOnset * mouthFade;

    const float longitudinalDepthProfile = lerp(1.0, 0.44, pow(clampedFraction, 0.70));
    const float incisionWeight = concaveCrossProfile * longitudinalEnvelope;
    incisionStrengthOut = incisionWeight;
    return maximumIncisionDepthMeters * incisionWeight * longitudinalDepthProfile;
}

float evaluateDiffusiveMacroSkeletonMeters(float2 domainHorizontalMeters, float2 troughWarpMeters,
                                           out float2 warpedMetersOut, out float outerSafetyMaskOut,
                                           out float headwaterIncisionOut) {
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(-2.1, 3.7), 2u, 13411u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(4.5, -2.8), 2u, 14557u)) * 460.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Broad walkable rounded upland ridgeways converging at (1040, -500) with natural asymmetric profiles.
    const float mainWestRidgeway = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1040.0, -500.0), float2(-4680.0, 340.0), -620.0, 1460.0, 0.0, 1480.0, 1380.0, 1340.0,
        1280.0, 0.22, 210.0, 1.68, 1.00);
    const float mainEastRidgeway = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1040.0, -500.0), float2(4360.0, 960.0), 420.0, 1430.0, 0.0, 1360.0, 1280.0, 1180.0,
        1240.0, 0.20, 195.0, 1.68, 1.06);
    const float spurNorthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1040.0, -500.0), float2(2420.0, -4020.0), 340.0, 1380.0, 0.0, 1200.0, 1300.0, 1200.0,
        1300.0, 0.20, 200.0, 1.70, 1.08);

    // 2. Branching secondary & tertiary rounded interfluve spurs separating sculpted dendritic upland valleys.
    const float spurSouthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1740.0, -180.0), float2(3360.0, 3620.0), 340.0, 1140.0, 0.0, 1020.0, 1180.0, 1080.0,
        1240.0, 0.20, 185.0, 1.72, 1.04);
    const float spurSouthCentral = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-260.0, -340.0), float2(-780.0, 3960.0), -360.0, 1140.0, 0.0, 1060.0, 1200.0, 1020.0,
        1180.0, 0.20, 185.0, 1.72, 1.04);
    const float spurSouthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1860.0, -240.0), float2(-3560.0, 3780.0), 460.0, 1100.0, 0.0, 1080.0, 1220.0, 1040.0,
        1180.0, 0.20, 185.0, 1.72, 1.04);
    const float spurNorthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2160.0, -620.0), float2(-3120.0, -3980.0), -320.0, 1060.0, 0.0, 1080.0, 1220.0, 1040.0,
        1180.0, 0.20, 180.0, 1.72, 1.04);
    const float spurMidWestFinger = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1060.0, -140.0), float2(-1620.0, 2980.0), 210.0, 920.0, 0.0, 620.0, 740.0, 640.0, 760.0,
        0.16, 130.0, 1.74, 1.08);

    float skeletonMeters = evaluateSmoothMaximumZeroPreserving(mainWestRidgeway, mainEastRidgeway, 275.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurNorthEast, 275.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthEast, 280.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthCentral, 285.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthWest, 280.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurNorthWest, 280.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurMidWestFinger, 220.0);

    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4620.0, 4960.0, edgeDistance);
    const float uncarvedReliefMeters = max(skeletonMeters * outerSafetyMask, 0.0);

    // 3. Branching dendritic headwater valleys, concave-amphitheater bowls, and tributary side ravines.
    const float2 troughCoordinates = domainHorizontalMeters + troughWarpMeters;
    float mainIncision = 0.0;
    const float mainCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(920.0, -140.0), float2(1480.0, 4480.0), -260.0, 360.0, 880.0, 420.0, 520.0,
        mainIncision);
    float northIncision = 0.0;
    const float northCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-1180.0, -920.0), float2(-540.0, -4380.0), 220.0, 370.0, 820.0, 440.0, 420.0,
        northIncision);
    float southWestIncision = 0.0;
    const float southWestCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-1140.0, 120.0), float2(-2240.0, 4250.0), 240.0, 340.0, 800.0, 420.0, 390.0,
        southWestIncision);
    float centralCorrieIncision = 0.0;
    const float centralCorrieCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(640.0, -20.0), float2(120.0, 3420.0), 210.0, 290.0, 640.0, 360.0, 340.0,
        centralCorrieIncision);
    float eastSideIncision = 0.0;
    const float eastSideCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(1980.0, 40.0), float2(4360.0, 2480.0), -180.0, 250.0, 620.0, 360.0, 330.0,
        eastSideIncision);
    float westSideIncision = 0.0;
    const float westSideCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-2480.0, 60.0), float2(-4460.0, 2120.0), 190.0, 260.0, 660.0, 380.0, 320.0,
        westSideIncision);
    float northEastCorrieIncision = 0.0;
    const float northEastCorrieCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(1280.0, -780.0), float2(3820.0, -1980.0), -210.0, 240.0, 580.0, 340.0, 310.0,
        northEastCorrieIncision);
    float southTributaryIncision = 0.0;
    const float southTributaryCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-140.0, 680.0), float2(1180.0, 2420.0), -180.0, 190.0, 440.0, 280.0, 270.0,
        southTributaryIncision);

    const float combinedCutMeters = mainCutMeters + northCutMeters + southWestCutMeters + centralCorrieCutMeters +
                                    eastSideCutMeters + westSideCutMeters + northEastCorrieCutMeters +
                                    southTributaryCutMeters;
    const float maximumSafeCutMeters = uncarvedReliefMeters * 0.72;
    const float clampedCutMeters = evaluateSmoothMinimum(combinedCutMeters, maximumSafeCutMeters, 105.0);

    warpedMetersOut = warpedMeters;
    outerSafetyMaskOut = outerSafetyMask;
    headwaterIncisionOut = saturate(max(
        max(max(mainIncision, northIncision), max(southWestIncision * 0.90, centralCorrieIncision * 0.95)),
        max(max(eastSideIncision * 0.85, westSideIncision * 0.85),
            max(northEastCorrieIncision * 0.88, southTributaryIncision * 0.85))));
    return max(uncarvedReliefMeters - max(clampedCutMeters, 0.0), 0.0);
}

void evaluateDiffusiveUplandMassif(float2 domainHorizontalMeters, out float elevationMetersOut,
                                   out float rockExposureOut, out float structuralSharpnessOut,
                                   out float incisionMaskOut, out float dipTangentOut) {
    const float2 troughWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00028 + float2(1.7, -3.1), 2u, 19231u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00028 + float2(-2.9, 4.2), 2u, 20117u)) * 270.0;

    float2 warpedMeters = float2(0.0, 0.0);
    float outerSafetyMask = 0.0;
    float headwaterIncision = 0.0;
    const float centerSkeletonMeters = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters, troughWarpMeters, warpedMeters, outerSafetyMask, headwaterIncision);

    const float probeStepMeters = 185.0;
    float2 unusedWarp = float2(0.0, 0.0);
    float unusedSafety = 0.0;
    float unusedIncision = 0.0;
    const float eastSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), troughWarpMeters, unusedWarp, unusedSafety,
        unusedIncision);
    const float westSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters - float2(probeStepMeters, 0.0), troughWarpMeters, unusedWarp, unusedSafety,
        unusedIncision);
    const float southSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), troughWarpMeters, unusedWarp, unusedSafety,
        unusedIncision);
    const float northSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters - float2(0.0, probeStepMeters), troughWarpMeters, unusedWarp, unusedSafety,
        unusedIncision);

    const float2 macroGradient =
        float2(eastSkeleton - westSkeleton, southSkeleton - northSkeleton) / (2.0 * probeStepMeters);
    const float macroSlopeMagnitude = length(macroGradient);
    const float macroCurvatureNormalized =
        (eastSkeleton + westSkeleton + southSkeleton + northSkeleton - 4.0 * centerSkeletonMeters) / probeStepMeters;
    // Protect ONLY the broad convex walkable upper ridgeways so flanks & headwalls erode boldly into dendritic spurs.
    const float crownConvexityTaper = 1.0 - smoothstep(0.10, 0.52, -macroCurvatureNormalized);

    const float3 rollingUplands = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-520.0, 380.0), 1.0 / 2250.0, 4u, 1.94, 0.48, 0.32, 0.54, 0.14, 0.68, 16333u);
    const float modulatedReliefMeters = centerSkeletonMeters * lerp(0.76, 1.24, rollingUplands.x) * outerSafetyMask;
    const float footprintMask = smoothstep(24.0, 360.0, centerSkeletonMeters);
    const float culminationMask = smoothstep(1180.0, 1460.0, modulatedReliefMeters);

    // Bold sculptural Meso multifractal (140..720 m, 4 clean octaves, zero fine dust) carves asymmetric secondary
    // hillside spurs & valley shoulders across 10-28 deg flanks while keeping gentle valley basins & crowns calm.
    const float flankMesoMeters = evaluateSlopeModulatedMesoTurbulenceMeters(
        warpedMeters, macroGradient, 700.0, 4u, 0.62, 0.28, 0.70, 0.11, 0.30, 84.0, 22307u);

    // Two clean non-periodic downslope branching creek-ravine scales (380 m + 195 m) carve genuine dendritic valleys.
    const float broadSwaleIncision =
        evaluateFlowAlignedConcaveChute2D(domainHorizontalMeters, macroGradient, 380.0, 2.10, 1.42, 21107u);
    const float tributaryRavineIncision =
        evaluateFlowAlignedConcaveChute2D(domainHorizontalMeters + float2(-240.0, 190.0), macroGradient, 195.0, 1.90,
                                          1.52, 24137u);
    const float headwallSteepMask =
        smoothstep(0.20, 0.52, macroSlopeMagnitude) * smoothstep(0.14, 0.52, headwaterIncision) *
        smoothstep(160.0, 440.0, modulatedReliefMeters) * crownConvexityTaper;
    const float generalFlankMask =
        smoothstep(0.115, 0.34, macroSlopeMagnitude) * smoothstep(95.0, 320.0, modulatedReliefMeters) * footprintMask *
        crownConvexityTaper;

    const float mesoFlankSupport = smoothstep(85.0, 280.0, modulatedReliefMeters) * crownConvexityTaper * outerSafetyMask;
    const float swaleCutMeters =
        broadSwaleIncision * (68.0 * generalFlankMask + 52.0 * headwallSteepMask) +
        tributaryRavineIncision * (34.0 * generalFlankMask + 26.0 * headwallSteepMask);
    const float finalElevationMeters =
        48.0 + max(modulatedReliefMeters + flankMesoMeters * mesoFlankSupport - swaleCutMeters, 0.0);

    const float rockExposure = saturate(
        max(smoothstep(0.34, 0.66, macroSlopeMagnitude),
            culminationMask * smoothstep(0.24, 0.52, macroSlopeMagnitude) * 0.58));

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(headwallSteepMask * 0.72 + rockExposure * 0.42);
    incisionMaskOut = saturate(headwaterIncision * 0.60 + broadSwaleIncision * generalFlankMask * 0.30);
    dipTangentOut = 0.42;
}
