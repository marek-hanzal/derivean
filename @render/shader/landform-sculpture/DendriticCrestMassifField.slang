// Regime 0: High-relief asymmetric dendritic branching crest massif — fuses an unmistakable branching watershed
// divide skeleton with a weighty pitched 4-ridge asymmetric pyramidal horn confluence, continuous unbroken radiating
// ridge arms (zero root-cap creases), smooth concave inter-ridge bowls, 5-octave non-folding isotropic Simplex eroded
// multifractal, strictly monotonic downslope concave chutes guided by wide-scale macro skeleton curvature, and silky
// concave debris aprons. Strictly physical-geometric mechanisms — zero named geological entities, zero Voronoi.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateConcaveSectorBowlMeters(float2 warpedMeters, float2 bowlCenterMeters, float2 bowlRadiiMeters,
                                      float bowlDepthMeters) {
    const float2 scaledOffset = (warpedMeters - bowlCenterMeters) / max(bowlRadiiMeters, float2(120.0, 120.0));
    return bowlDepthMeters * exp(-0.5 * dot(scaledOffset, scaledOffset));
}

// Smooth macro watershed divide skeleton (zero high-frequency multifractal noise) so wide central-difference gradients
// and convexity protection remain C-infinity smooth without pitting local noise pockets or tracing arm seams.
float evaluateDendriticMacroSkeletonMeters(float2 domainHorizontalMeters, out float2 warpedMetersOut,
                                           out float broadShoulderWeightOut, out float troughCorridorMaskOut,
                                           out float outerSafetyMaskOut) {
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(2.3, -1.7), 2u, 1103u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(-3.9, 2.5), 2u, 2311u)) * 520.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Primary asymmetric pyramidal horn confluence: 4 continuous unbroken unequal-azimuth pitched arête arms
    //    radiating cleanly from (-960, -360) with zero radial summit knob and zero mid-ridge root-cap seam.
    const float armWestSouthwest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, -360.0), float2(-4240.0, 1480.0), 420.0, 1820.0, 0.0, 820.0, 1140.0, 1180.0,
        1380.0, 0.05, 50.0, 1.58, 1.24);
    const float armNorthNorthwest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, -360.0), float2(-2580.0, -4080.0), -420.0, 1790.0, 0.0, 980.0, 1240.0, 740.0,
        1060.0, 0.05, 52.0, 1.62, 1.28);
    const float armEastHornButtress = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, -360.0), float2(380.0, 440.0), -190.0, 1750.0, 0.0, 680.0, 860.0, 800.0, 980.0,
        0.05, 48.0, 1.64, 1.36);
    const float armSouthForelandSpine = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, -360.0), float2(-220.0, 4040.0), -520.0, 1720.0, 0.0, 920.0, 1280.0, 780.0,
        1120.0, 0.08, 58.0, 1.66, 1.40);
    const float armHighColLink = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-640.0, -680.0), float2(1980.0, -1060.0), -340.0, 1020.0, 950.0, 780.0, 860.0, 900.0,
        880.0, 0.14, 82.0, 1.74, 1.10);

    // Branching sub-spurs whose roots tuck cleanly beneath their parent ridge spines (zero root-cap crease).
    const float subSpurSouthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2260.0, 460.0), float2(-3040.0, 3580.0), 320.0, 860.0, 0.0, 880.0, 1120.0, 920.0, 1140.0,
        0.14, 78.0, 1.74, 1.24);
    const float subSpurFarWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1820.0, -1820.0), float2(-4240.0, -2140.0), 280.0, 880.0, 0.0, 880.0, 1080.0, 840.0,
        1040.0, 0.14, 76.0, 1.72, 1.24);
    const float subSpurSouthFootslope = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, 1680.0), float2(-2080.0, 4060.0), -220.0, 560.0, 0.0, 780.0, 980.0, 840.0,
        1040.0, 0.18, 88.0, 1.80, 1.24);

    float primaryHornMeters = evaluateSmoothMaximumZeroPreserving(armWestSouthwest, armNorthNorthwest, 108.0);
    primaryHornMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, armEastHornButtress, 112.0);
    primaryHornMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, armSouthForelandSpine, 130.0);
    float primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, subSpurSouthWest, 185.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurFarWest, 185.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurSouthFootslope, 175.0);

    // 2. Subordinate offset east-northeast massif complex with 3 clean pitched converging arms.
    const float armEastSoutheast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2040.0, -1060.0), float2(4300.0, 1540.0), 380.0, 1360.0, 0.0, 920.0, 1200.0, 840.0,
        1060.0, 0.09, 54.0, 1.66, 1.24);
    const float armNorthNortheast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2040.0, -1060.0), float2(1420.0, -4040.0), 340.0, 1320.0, 0.0, 840.0, 1080.0, 900.0,
        1140.0, 0.09, 52.0, 1.66, 1.26);
    const float armEastTroughWall = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2040.0, -1060.0), float2(2880.0, 3060.0), -340.0, 1240.0, 0.0, 800.0, 1060.0, 940.0,
        1180.0, 0.14, 68.0, 1.72, 1.22);
    const float subSpurNorthEastFootslope = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2460.0, -1380.0), float2(4220.0, -2940.0), -240.0, 620.0, 0.0, 780.0, 960.0, 820.0,
        980.0, 0.18, 86.0, 1.80, 1.24);

    float secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(armEastSoutheast, armNorthNortheast, 118.0);
    secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, armEastTroughWall, 130.0);
    secondarySkeletonMeters =
        evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, subSpurNorthEastFootslope, 175.0);

    float skeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, secondarySkeletonMeters, 180.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, armHighColLink * 0.72, 175.0);

    // Smooth concave headwall bowls nestled between the converging horn arms sculpt sweeping pyramidal rock faces.
    const float eastBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-180.0, -1040.0), float2(580.0, 520.0), 210.0);
    const float southEastBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-260.0, 780.0), float2(560.0, 620.0), 230.0);
    const float northWestBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-2320.0, -1220.0), float2(640.0, 580.0), 185.0);
    const float combinedBowlCutMeters = eastBowlMeters + southEastBowlMeters + northWestBowlMeters;
    const float safeBowlCutMeters = evaluateSmoothMinimum(combinedBowlCutMeters, skeletonMeters * 0.34, 80.0);
    skeletonMeters = max(skeletonMeters - max(safeBowlCutMeters, 0.0), 0.0);

    // Wide open sweeping central-south trough staying cleanly open all the way out to the southeast plain.
    float mainTroughProgress = 0.0;
    const float mainTroughDistance = evaluateCurvedPathDistanceMeters(
        warpedMeters, float2(520.0, -1650.0), float2(1380.0, 4650.0), -520.0, 220.0, mainTroughProgress);
    const float mainTroughHalfWidth = lerp(480.0, 1320.0, smoothstep(0.0, 1.0, mainTroughProgress));
    const float passKeepWeight = exp(-pow(mainTroughProgress / 0.16, 2.0)) * 0.48;
    const float mainTroughCarve =
        (1.0 - smoothstep(mainTroughHalfWidth * 0.26, mainTroughHalfWidth * 1.25, mainTroughDistance)) *
        (1.0 - passKeepWeight);

    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4620.0, 4960.0, edgeDistance);
    const float troughOpenedSkeletonMeters = skeletonMeters * (1.0 - 0.78 * mainTroughCarve) * outerSafetyMask;

    const float hornConfluenceZone = smoothstep(980.0, 1420.0, primaryHornMeters);
    const float broadShoulderWeight = saturate(
        smoothstep(300.0, 760.0, max(subSpurSouthWest, subSpurSouthFootslope)) * (1.0 - hornConfluenceZone) * 0.35);

    warpedMetersOut = warpedMeters;
    broadShoulderWeightOut = broadShoulderWeight;
    troughCorridorMaskOut = mainTroughCarve;
    outerSafetyMaskOut = outerSafetyMask;
    return troughOpenedSkeletonMeters;
}

float evaluateDendriticStructuralFieldMeters(float2 domainHorizontalMeters, float troughOpenedSkeletonMeters,
                                             float2 warpedMeters, float broadShoulderWeight, float outerSafetyMask) {
    const float adaptiveRidgeBevel = lerp(0.22, 0.34, broadShoulderWeight);
    const float adaptiveRidgeBlend = lerp(0.80, 0.58, broadShoulderWeight);
    const float3 erodedMassif = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(620.0, -410.0), 1.0 / 2400.0, 5u, 1.92, 0.47, adaptiveRidgeBevel, adaptiveRidgeBlend,
        0.16, 0.88, 7417u);

    const float tiltedSlabAxis = (warpedMeters.x * 0.78 + warpedMeters.y * 0.62) * 0.00095;
    const float tiltedSlabCross = (-warpedMeters.x * 0.62 + warpedMeters.y * 0.78) * 0.00050;
    const float macroSlabWave =
        evaluateSimplexNoiseWithGradient2D(float2(tiltedSlabAxis, tiltedSlabCross) + float2(2.1, -1.3), 9311u).x;
    const float asymmetricPlaneLift =
        (macroSlabWave + 0.18 * macroSlabWave * macroSlabWave) * 84.0 *
        smoothstep(480.0, 1180.0, troughOpenedSkeletonMeters) * (1.0 - 0.45 * broadShoulderWeight);

    const float sculptedSkeletonMeters =
        troughOpenedSkeletonMeters * lerp(0.76, 1.20, erodedMassif.x) + asymmetricPlaneLift;

    const float footslopeBand =
        smoothstep(14.0, 240.0, troughOpenedSkeletonMeters) *
        (1.0 - smoothstep(420.0, 940.0, troughOpenedSkeletonMeters));
    const float footslopeUndulationMeters =
        (evaluateSimplexFractalNoise2D(warpedMeters * 0.00052 + float2(4.1, -2.9), 3u, 8837u) * 0.5 + 0.5) * 110.0 *
        footslopeBand * outerSafetyMask;

    return 48.0 + max(sculptedSkeletonMeters + footslopeUndulationMeters, 0.0);
}

void evaluateDendriticCrestMassif(float2 domainHorizontalMeters, out float elevationMetersOut,
                                  out float rockExposureOut, out float structuralSharpnessOut,
                                  out float incisionMaskOut, out float dipTangentOut) {
    float2 warpedMeters = float2(0.0, 0.0);
    float broadShoulderWeight = 0.0;
    float troughCorridorMask = 0.0;
    float outerSafetyMask = 0.0;
    const float centerSkeletonMeters = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters, warpedMeters, broadShoulderWeight, troughCorridorMask, outerSafetyMask);

    // Wide-scale smooth macro gradient & convexity protection on the un-noised skeleton protect crests cleanly without
    // selectively tracing narrow smooth-maximum junctions or pitting local multifractal hollows.
    const float probeStepMeters = 180.0;
    float2 unusedWarp = float2(0.0, 0.0);
    float unusedShoulder = 0.0;
    float unusedTrough = 0.0;
    float unusedSafety = 0.0;
    const float eastSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), unusedWarp, unusedShoulder, unusedTrough, unusedSafety);
    const float westSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters - float2(probeStepMeters, 0.0), unusedWarp, unusedShoulder, unusedTrough, unusedSafety);
    const float southSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), unusedWarp, unusedShoulder, unusedTrough, unusedSafety);
    const float northSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters - float2(0.0, probeStepMeters), unusedWarp, unusedShoulder, unusedTrough, unusedSafety);

    const float2 macroGradient =
        float2(eastSkeleton - westSkeleton, southSkeleton - northSkeleton) / (2.0 * probeStepMeters);
    const float macroSlopeMagnitude = length(macroGradient);
    const float macroCurvatureNormalized =
        (eastSkeleton + westSkeleton + southSkeleton + northSkeleton - 4.0 * centerSkeletonMeters) / probeStepMeters;
    const float crownConvexityTaper = 1.0 - smoothstep(0.08, 0.56, -macroCurvatureNormalized);

    const float baseElevationMeters = evaluateDendriticStructuralFieldMeters(
        domainHorizontalMeters, centerSkeletonMeters, warpedMeters, broadShoulderWeight, outerSafetyMask);
    const float baseReliefMeters = max(baseElevationMeters - 48.0, 0.0);
    const float footprintMask = smoothstep(25.0, 480.0, centerSkeletonMeters);

    const float primaryChuteIncision =
        evaluateFlowAlignedConcaveChute2D(domainHorizontalMeters, macroGradient, 440.0, 1.85, 1.45, 10111u);
    const float erosionFlankGate = smoothstep(0.28, 0.62, macroSlopeMagnitude) *
                                   smoothstep(240.0, 620.0, baseReliefMeters) *
                                   (1.0 - 0.50 * broadShoulderWeight) * crownConvexityTaper *
                                   smoothstep(0.08, 0.35, footprintMask);
    const float steepHeadwallBoost = smoothstep(0.52, 0.88, macroSlopeMagnitude);
    const float chuteCutMeters = primaryChuteIncision * lerp(34.0, 56.0, steepHeadwallBoost) * erosionFlankGate;
    const float carvedBedrockMeters = max(baseElevationMeters - chuteCutMeters, 48.0);

    const float apronReliefMeters =
        380.0 * smoothstep(80.0, 620.0, baseReliefMeters) *
        (1.0 - 0.40 * smoothstep(620.0, 1450.0, baseReliefMeters)) *
        (1.0 - 0.52 * troughCorridorMask) * footprintMask;
    const float finalReliefMeters =
        evaluateSmoothMaximumZeroPreserving(max(carvedBedrockMeters - 48.0, 0.0), apronReliefMeters, 74.0);
    const float finalElevationMeters = 48.0 + finalReliefMeters;

    const float rockExposure = saturate(
        smoothstep(0.28, 0.60, macroSlopeMagnitude) *
        smoothstep(-8.0, 68.0, (carvedBedrockMeters - 48.0) - apronReliefMeters) *
        smoothstep(210.0, 540.0, baseReliefMeters) * (1.0 - 0.40 * broadShoulderWeight));
    const float chuteIncisionMask = saturate(primaryChuteIncision * erosionFlankGate);
    const float dipVariation = evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00022, 12743u).x;

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(rockExposure * 0.82 + chuteIncisionMask * 0.25);
    incisionMaskOut = chuteIncisionMask;
    dipTangentOut = lerp(0.55, 0.88, dipVariation * 0.5 + 0.5);
}
