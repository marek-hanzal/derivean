// Regime 1: Stocky broad cohesively coalesced old-orogen upland massif — wide rolling elevated dome-table body
// (zero skinny radiating octopus arms, zero central X-hub), proud broad-shouldered walkable culmination (14..24 deg
// sweeping flanks, zero pinched cone/needle), staggered non-parallel wide rounded shoulders, open draining sweeping
// valleys (zero closed pool depressions), and oblique bedrock ribs + soft winding Y-branching valleys.
// Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateBroadUplandDomeMeters(float2 warpedMeters, float2 centerMeters, float2 radiiMeters,
                                    float rotationRadians, float peakHeightMeters, float domeExponent) {
    const float2 deltaMeters = warpedMeters - centerMeters;
    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 rotatedMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                        -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);
    const float2 normalizedOffset = rotatedMeters / max(radiiMeters, float2(200.0, 200.0));
    const float radialSquared = dot(normalizedOffset, normalizedOffset);
    return peakHeightMeters * evaluateSafeLandformNonNegativePower(saturate(1.0 - radialSquared), domeExponent);
}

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
    const float signedLateralMeters = dot(relativeMeters, normalUnit) - lateralArcMeters * sin(clampedFraction * 3.14159265);

    const float activeHalfWidthMeters = lerp(headHalfWidthMeters, mouthHalfWidthMeters, smoothstep(0.0, 1.0, clampedFraction));
    const float organicWidthModulation =
        1.0 + 0.16 * evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00090 + headStartMeters * 0.0006, 18401u).x;
    const float lateralRatio = signedLateralMeters / max(activeHalfWidthMeters * organicWidthModulation, 160.0);
    const float concaveCrossProfile = exp(-0.5 * lateralRatio * lateralRatio * 1.42);

    const float headOnset = smoothstep(-headFadeLengthMeters * 0.55, headFadeLengthMeters, alongMeters);
    const float mouthFade = 1.0 - smoothstep(0.80, 1.08, alongMeters / troughLengthMeters);
    const float incisionWeight = concaveCrossProfile * headOnset * mouthFade;
    incisionStrengthOut = incisionWeight;
    return maximumIncisionDepthMeters * incisionWeight *
           lerp(1.0, 0.52, evaluateSafeLandformNonNegativePower(clampedFraction, 0.72));
}

// Stocky coalesced upland body + sinuous broad-crowned primary divide + staggered non-parallel wide shoulders.
float evaluateDiffusiveMacroSkeletonMeters(float2 domainHorizontalMeters, float2 troughWarpMeters,
                                           out float2 warpedMetersOut, out float outerSafetyMaskOut,
                                           out float headwaterIncisionOut) {
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00018 + float2(-2.1, 3.7), 2u, 13411u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00018 + float2(4.5, -2.8), 2u, 14557u)) * 460.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Massive cohesive elevated upland massif core (C1-smooth exponent 1.92 feathers gently with zero perimeter
    //    ring seam while filling inter-spur gaps with rolling high moorland shoulders — zero skinny octopus arms!).
    const float centralEastDome =
        evaluateBroadUplandDomeMeters(warpedMeters, float2(740.0, -540.0), float2(3520.0, 2940.0), -0.32, 880.0, 1.92);
    const float westCoreDome =
        evaluateBroadUplandDomeMeters(warpedMeters, float2(-1760.0, -180.0), float2(3220.0, 2760.0), 0.42, 810.0, 1.94);
    const float southWestBenchDome =
        evaluateBroadUplandDomeMeters(warpedMeters, float2(-1640.0, 1560.0), float2(2760.0, 2320.0), -0.45, 650.0, 1.96);
    const float northEastApronDome =
        evaluateBroadUplandDomeMeters(warpedMeters, float2(1880.0, -1580.0), float2(2660.0, 2240.0), 0.56, 640.0, 1.96);

    float uplandBaseMeters = evaluateSmoothMaximumZeroPreserving(centralEastDome, westCoreDome, 320.0);
    uplandBaseMeters = evaluateSmoothMaximumZeroPreserving(uplandBaseMeters, southWestBenchDome, 300.0);
    uplandBaseMeters = evaluateSmoothMaximumZeroPreserving(uplandBaseMeters, northEastApronDome, 290.0);

    // 2. Broad-shouldered stocky tri-faceted culmination at (760, -560): gentle 14..23 deg climbing slopes and wide
    //    walkable rounded crest (280..310 m crest radius -> ZERO pinched cone or narrow fin!).
    const float uplandWestDivide = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(760.0, -560.0), float2(-3860.0, 420.0), -520.0, 1280.0, 0.0, 2120.0, 2320.0, 1980.0,
        2180.0, 0.0, 305.0, 1.34, 1.02);
    const float uplandNorthEastDivide = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(760.0, -560.0), float2(3620.0, -2840.0), 400.0, 1260.0, 0.0, 1980.0, 2220.0, 2040.0,
        2280.0, 0.0, 295.0, 1.36, 1.06);
    const float uplandSouthEastRidgeway = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(760.0, -560.0), float2(2620.0, 3580.0), -460.0, 1250.0, 0.0, 1960.0, 2200.0, 2080.0,
        2320.0, 0.0, 285.0, 1.36, 1.06);

    // 3. Staggered wide rounded secondary shoulders fanning across distinct azimuths (-126, +24, +112, +144 deg).
    const float shoulderNorthWestBroad = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1320.0, -680.0), float2(-3380.0, -3420.0), -300.0, 1020.0, 0.0, 1720.0, 1980.0, 1760.0,
        2020.0, 0.0, 250.0, 1.38, 1.06);
    const float shoulderSouthWestBroad = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1940.0, -180.0), float2(-3280.0, 3260.0), 360.0, 990.0, 0.0, 1740.0, 2000.0, 1700.0,
        1960.0, 0.0, 245.0, 1.38, 1.06);
    const float shoulderSouthCentralBroad = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-520.0, 620.0), float2(-1560.0, 3580.0), -240.0, 900.0, 0.0, 1540.0, 1820.0, 1600.0,
        1880.0, 0.0, 235.0, 1.40, 1.08);
    const float shoulderEastBroad = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1740.0, 140.0), float2(3880.0, 1220.0), 240.0, 960.0, 0.0, 1580.0, 1820.0, 1620.0,
        1860.0, 0.0, 235.0, 1.40, 1.08);

    float divideMeters = evaluateSmoothMaximumZeroPreserving(uplandWestDivide, uplandNorthEastDivide, 300.0);
    divideMeters = evaluateSmoothMaximumZeroPreserving(divideMeters, uplandSouthEastRidgeway, 300.0);
    divideMeters = evaluateSmoothMaximumZeroPreserving(divideMeters, shoulderNorthWestBroad, 310.0);
    divideMeters = evaluateSmoothMaximumZeroPreserving(divideMeters, shoulderSouthWestBroad, 310.0);
    divideMeters = evaluateSmoothMaximumZeroPreserving(divideMeters, shoulderSouthCentralBroad, 300.0);
    divideMeters = evaluateSmoothMaximumZeroPreserving(divideMeters, shoulderEastBroad, 295.0);

    const float skeletonMeters = evaluateSmoothMaximumZeroPreserving(uplandBaseMeters, divideMeters, 330.0);
    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4260.0, 4880.0, edgeDistance);
    const float uncarvedReliefMeters = max(skeletonMeters * outerSafetyMask, 0.0);

    // 4. Five monotonically draining, softly recessed sinuous upland drainage valleys starting WELL BELOW the broad
    //    summit crown and opening cleanly all the way to the outer foreland (zero closed depression bowls!).
    const float2 troughCoordinates = domainHorizontalMeters + troughWarpMeters;
    float southMainIncision = 0.0;
    const float southMainCut = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(340.0, 320.0), float2(640.0, 4620.0), -460.0, 440.0, 1120.0, 580.0, 360.0,
        southMainIncision);
    float northBasinIncision = 0.0;
    const float northBasinCut = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-460.0, -1180.0), float2(180.0, -4480.0), 340.0, 400.0, 920.0, 520.0, 290.0,
        northBasinIncision);
    float southWestIncision = 0.0;
    const float southWestCut = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-1560.0, 620.0), float2(-2760.0, 4480.0), 300.0, 380.0, 880.0, 500.0, 270.0,
        southWestIncision);
    float eastValleyIncision = 0.0;
    const float eastValleyCut = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(1840.0, -680.0), float2(4520.0, -760.0), -300.0, 360.0, 840.0, 480.0, 250.0,
        eastValleyIncision);
    float westValleyIncision = 0.0;
    const float westValleyCut = evaluateSmoothConcaveHeadwaterCutMeters(
        troughCoordinates, float2(-2360.0, -760.0), float2(-4580.0, -1520.0), 260.0, 340.0, 780.0, 460.0, 235.0,
        westValleyIncision);

    const float combinedCutMeters = southMainCut + northBasinCut + southWestCut + eastValleyCut + westValleyCut;
    const float maximumSafeCutMeters = uncarvedReliefMeters * 0.48;
    const float clampedCutMeters = evaluateSmoothMinimum(combinedCutMeters, maximumSafeCutMeters, 125.0);

    warpedMetersOut = warpedMeters;
    outerSafetyMaskOut = outerSafetyMask;
    headwaterIncisionOut = saturate(max(
        max(southMainIncision, northBasinIncision),
        max(southWestIncision * 0.90, max(eastValleyIncision * 0.85, westValleyIncision * 0.85))));
    return max(uncarvedReliefMeters - max(clampedCutMeters, 0.0), 0.0);
}

// Broad oblique lithologic undulations + wide softened fracture corridors matched via shared bedrock fabric signals
// to Regime 1 GPU erosion so runoff deflects obliquely into soft winding Y-branching valleys (zero vertical pleats!).
float evaluateUplandObliqueStructureMeters(float2 domainHorizontalMeters, float reliefMeters,
                                           float macroSlopeMagnitude) {
    const float3 fabricSignals = evaluateObliqueBedrockFabricSignals(domainHorizontalMeters, reliefMeters, 0.18, 2.1);
    const float flankGate = smoothstep(0.10, 0.32, macroSlopeMagnitude) * smoothstep(95.0, 320.0, reliefMeters);
    return (fabricSignals.x * 36.0 - fabricSignals.z * 46.0) * flankGate;
}

void evaluateDiffusiveUplandMassif(float2 domainHorizontalMeters, out float elevationMetersOut,
                                   out float rockExposureOut, out float structuralSharpnessOut,
                                   out float incisionMaskOut, out float dipTangentOut) {
    const float2 troughWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(1.7, -3.1), 2u, 19231u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(-2.9, 4.2), 2u, 20117u)) * 280.0;

    float2 warpedMeters = float2(0.0, 0.0);
    float outerSafetyMask = 0.0;
    float headwaterIncision = 0.0;
    const float centerSkeletonMeters = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters, troughWarpMeters, warpedMeters, outerSafetyMask, headwaterIncision);

    const float probeStepMeters = 195.0;
    float2 unusedWarp = float2(0.0, 0.0);
    float unusedSafety = 0.0;
    float unusedIncision = 0.0;
    const float eastSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), troughWarpMeters, unusedWarp, unusedSafety, unusedIncision);
    const float westSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters - float2(probeStepMeters, 0.0), troughWarpMeters, unusedWarp, unusedSafety, unusedIncision);
    const float southSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), troughWarpMeters, unusedWarp, unusedSafety, unusedIncision);
    const float northSkeleton = evaluateDiffusiveMacroSkeletonMeters(
        domainHorizontalMeters - float2(0.0, probeStepMeters), troughWarpMeters, unusedWarp, unusedSafety, unusedIncision);

    const float2 macroGradient =
        float2(eastSkeleton - westSkeleton, southSkeleton - northSkeleton) / (2.0 * probeStepMeters);
    const float macroSlopeMagnitude = length(macroGradient);
    const float macroCurvatureNormalized =
        (eastSkeleton + westSkeleton + southSkeleton + northSkeleton - 4.0 * centerSkeletonMeters) / probeStepMeters;
    // Keep broad walkable upper ridgeways and summit crown calm while flanks sculpt into soft winding Y-valleys.
    const float crownConvexityTaper = 1.0 - smoothstep(0.06, 0.36, -macroCurvatureNormalized);

    const float3 rollingUplands = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-520.0, 380.0), 1.0 / 2450.0, 4u, 1.92, 0.46, 0.36, 0.44, 0.12, 0.68, 16333u);
    const float modulatedReliefMeters = centerSkeletonMeters * lerp(0.84, 1.16, rollingUplands.x) * outerSafetyMask;
    const float culminationMask = smoothstep(1060.0, 1300.0, modulatedReliefMeters);

    const float flankMesoMeters = evaluateSlopeModulatedMesoTurbulenceMeters(
        warpedMeters, macroGradient, 820.0, 4u, 0.42, 0.28, 0.62, 0.09, 0.28, 74.0, 22307u);
    const float obliqueStructureMeters =
        evaluateUplandObliqueStructureMeters(domainHorizontalMeters, modulatedReliefMeters, macroSlopeMagnitude);

    const float mesoFlankSupport =
        smoothstep(75.0, 260.0, modulatedReliefMeters) * crownConvexityTaper * outerSafetyMask;
    const float finalElevationMeters =
        48.0 + max(modulatedReliefMeters + (flankMesoMeters + obliqueStructureMeters) * mesoFlankSupport, 0.0);

    const float rockExposure = saturate(
        max(smoothstep(0.36, 0.68, macroSlopeMagnitude),
            culminationMask * smoothstep(0.24, 0.50, macroSlopeMagnitude) * 0.48));
    const float headwallSteepMask =
        smoothstep(0.22, 0.52, macroSlopeMagnitude) * smoothstep(0.16, 0.55, headwaterIncision) *
        smoothstep(160.0, 420.0, modulatedReliefMeters) * crownConvexityTaper;

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(headwallSteepMask * 0.58 + rockExposure * 0.38);
    incisionMaskOut = saturate(headwaterIncision * 0.55);
    dipTangentOut = 0.40;
}
