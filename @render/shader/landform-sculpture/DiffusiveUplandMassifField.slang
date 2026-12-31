// Regime 1: Broad diffusively eroded upland massif — sweeping continuous rounded convex ridgeways converging into a
// natural walkable asymmetric tri-ridge culmination (zero circular button cap, zero root-cap seams), radiating broad
// spurs separated by open concave headwater troughs, 4-octave diffusive Simplex rolling relief, and wide-scale
// macro-skeleton-guided concave flank swales (zero dimples/pockmarks, zero hatching, zero beads).
// Strictly physical-geometric mechanisms — zero Voronoi, zero named geological entities.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

// Smooth C-infinity concave parabolic/Gaussian open headwater trough carved organically downslope between broad
// radiating spurs — zero flat-floor wedge clamps, zero raised horseshoe crater lips, zero longitudinal seams.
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
        1.0 + 0.14 * evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00095 + headStartMeters * 0.0007, 18401u).x;
    const float effectiveHalfWidthMeters = max(activeHalfWidthMeters * organicWidthModulation, 140.0);

    const float lateralRatio = signedLateralMeters / effectiveHalfWidthMeters;
    const float concaveCrossProfile = exp(-0.5 * lateralRatio * lateralRatio * 1.45);

    const float headOnset = smoothstep(-headFadeLengthMeters * 0.65, headFadeLengthMeters, alongMeters);
    const float mouthFade = 1.0 - smoothstep(0.76, 1.06, alongMeters / troughLengthMeters);
    const float longitudinalEnvelope = headOnset * mouthFade;

    const float longitudinalDepthProfile = lerp(1.0, 0.42, pow(clampedFraction, 0.72));
    const float incisionWeight = concaveCrossProfile * longitudinalEnvelope;
    incisionStrengthOut = incisionWeight;
    return maximumIncisionDepthMeters * incisionWeight * longitudinalDepthProfile;
}

// Smooth macro carved upland skeleton (zero high-frequency noise) with tucked spur roots and generous smooth blends
// so broad ridgeways sweep seamlessly up into the asymmetric tri-ridge summit with zero junction creases.
float evaluateDiffusiveMacroSkeletonMeters(float2 domainHorizontalMeters, float2 troughWarpMeters,
                                           out float2 warpedMetersOut, out float outerSafetyMaskOut,
                                           out float headwaterIncisionOut) {
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00018 + float2(-2.1, 3.7), 2u, 13411u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00018 + float2(4.5, -2.8), 2u, 14557u)) * 480.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Three continuous unbroken broad asymmetric ridgeways converging cleanly at (1040, -500) to form a natural
    //    walkable tri-faceted upland culmination (zero button cap, zero overlapping bridge root-cap seam).
    const float mainWestRidgeway = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1040.0, -500.0), float2(-4680.0, 340.0), -620.0, 1560.0, 0.0, 1620.0, 1480.0, 1460.0,
        1380.0, 0.20, 210.0, 1.76, 1.08);
    const float mainEastRidgeway = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1040.0, -500.0), float2(4360.0, 960.0), 420.0, 1530.0, 0.0, 1460.0, 1360.0, 1220.0,
        1300.0, 0.18, 195.0, 1.76, 1.15);
    const float spurNorthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1040.0, -500.0), float2(2420.0, -4020.0), 340.0, 1490.0, 0.0, 1260.0, 1360.0, 1260.0,
        1360.0, 0.20, 205.0, 1.78, 1.16);

    // 2. Radiating broad rounded secondary spurs whose roots tuck cleanly beneath the main ridge spines.
    const float spurSouthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1740.0, -180.0), float2(3360.0, 3620.0), 340.0, 1180.0, 0.0, 1180.0, 1300.0, 1240.0,
        1360.0, 0.22, 220.0, 1.82, 1.16);
    const float spurSouthCentral = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-260.0, -340.0), float2(-780.0, 3960.0), -360.0, 1120.0, 0.0, 1260.0, 1360.0, 1200.0,
        1300.0, 0.24, 240.0, 1.82, 1.16);
    const float spurSouthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1860.0, -240.0), float2(-3560.0, 3780.0), 460.0, 1080.0, 0.0, 1280.0, 1380.0, 1220.0,
        1320.0, 0.24, 240.0, 1.82, 1.16);
    const float spurNorthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2160.0, -620.0), float2(-3120.0, -3980.0), -320.0, 1020.0, 0.0, 1240.0, 1360.0, 1200.0,
        1300.0, 0.24, 235.0, 1.82, 1.16);

    float skeletonMeters = evaluateSmoothMaximumZeroPreserving(mainWestRidgeway, mainEastRidgeway, 240.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurNorthEast, 240.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthEast, 290.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthCentral, 300.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthWest, 290.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurNorthWest, 290.0);

    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4620.0, 4960.0, edgeDistance);
    const float uncarvedReliefMeters = max(skeletonMeters * outerSafetyMask, 0.0);

    // 3. Three smooth open concave headwater troughs nestled cleanly between the broad radiating spurs.
    const float2 troughCoordinates = domainHorizontalMeters + troughWarpMeters;
    float mainIncision = 0.0;
    const float mainCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(780.0, -20.0), float2(1460.0, 4480.0), -260.0, 460.0, 940.0, 520.0, 390.0,
        mainIncision);
    float northIncision = 0.0;
    const float northCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-1180.0, -960.0), float2(-540.0, -4380.0), 220.0, 430.0, 840.0, 500.0, 330.0,
        northIncision);
    float southWestIncision = 0.0;
    const float southWestCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-1160.0, 520.0), float2(-2240.0, 4250.0), 240.0, 450.0, 880.0, 560.0, 250.0,
        southWestIncision);

    const float combinedCutMeters = mainCutMeters + northCutMeters + southWestCutMeters;
    const float maximumSafeCutMeters = uncarvedReliefMeters * 0.68;
    const float clampedCutMeters = evaluateSmoothMinimum(combinedCutMeters, maximumSafeCutMeters, 100.0);

    warpedMetersOut = warpedMeters;
    outerSafetyMaskOut = outerSafetyMask;
    headwaterIncisionOut = saturate(max(mainIncision, max(northIncision, southWestIncision * 0.75)));
    return max(uncarvedReliefMeters - max(clampedCutMeters, 0.0), 0.0);
}

void evaluateDiffusiveUplandMassif(float2 domainHorizontalMeters, out float elevationMetersOut,
                                   out float rockExposureOut, out float structuralSharpnessOut,
                                   out float incisionMaskOut, out float dipTangentOut) {
    const float2 troughWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(1.7, -3.1), 2u, 19231u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(-2.9, 4.2), 2u, 20117u)) * 260.0;

    float2 warpedMeters = float2(0.0, 0.0);
    float outerSafetyMask = 0.0;
    float headwaterIncision = 0.0;
    const float centerSkeletonMeters = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters, troughWarpMeters, warpedMeters, outerSafetyMask, headwaterIncision);

    // Wide-scale smooth macro gradient & convexity protection on the un-noised upland skeleton keep broad convex
    // ridgeways completely seamless while allowing smooth sweeping concave downslope swales on flanks and headwalls.
    const float probeStepMeters = 220.0;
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
    const float crownConvexityTaper = 1.0 - smoothstep(0.05, 0.44, -macroCurvatureNormalized);

    const float3 rollingUplands = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-520.0, 380.0), 1.0 / 2650.0, 4u, 1.92, 0.46, 0.44, 0.38, 0.10, 0.68, 16333u);
    const float modulatedReliefMeters =
        centerSkeletonMeters * lerp(0.80, 1.20, rollingUplands.x) * outerSafetyMask;
    const float footprintMask = smoothstep(25.0, 440.0, centerSkeletonMeters);
    const float culminationMask = smoothstep(1260.0, 1540.0, modulatedReliefMeters);

    const float broadSwaleIncision =
        evaluateFlowAlignedConcaveChute2D(domainHorizontalMeters, macroGradient, 520.0, 2.0, 1.25, 21107u);
    const float headwallSteepMask =
        smoothstep(0.30, 0.66, macroSlopeMagnitude) * smoothstep(0.18, 0.65, headwaterIncision) *
        smoothstep(240.0, 560.0, modulatedReliefMeters) * crownConvexityTaper;
    const float generalFlankMask =
        smoothstep(0.16, 0.44, macroSlopeMagnitude) * smoothstep(140.0, 440.0, modulatedReliefMeters) * footprintMask *
        crownConvexityTaper;

    const float swaleCutMeters = broadSwaleIncision * (34.0 * generalFlankMask + 26.0 * headwallSteepMask);
    const float finalElevationMeters = 48.0 + max(modulatedReliefMeters - swaleCutMeters, 0.0);

    const float rockExposure = saturate(
        max(smoothstep(0.42, 0.76, macroSlopeMagnitude),
            culminationMask * smoothstep(0.30, 0.58, macroSlopeMagnitude) * 0.60));

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(headwallSteepMask * 0.72 + rockExposure * 0.40);
    incisionMaskOut = saturate(headwaterIncision * 0.62 + broadSwaleIncision * headwallSteepMask * 0.22);
    dipTangentOut = 0.42;
}
