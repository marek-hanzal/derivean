// Regime 0: Massive broad high-relief asymmetric dendritic crest massif — restores weighty full-bodied high-relief
// crest mass (zero thin crossed X-blades) with thick interlocking supporting spurs, natural asymmetric 4-ridge
// converging pyramidal horn confluence (zero circular button cap), strictly monotonic concave footslope transition
// (zero horizontal contour shelf/crease), and slope-modulated Meso multifractal (50..800 m) feeding the deterministic
// GPU hydraulic-thermal erosion pass. Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateConcaveSectorBowlMeters(float2 warpedMeters, float2 bowlCenterMeters, float2 bowlRadiiMeters,
                                      float bowlDepthMeters) {
    const float2 scaledOffset = (warpedMeters - bowlCenterMeters) / max(bowlRadiiMeters, float2(140.0, 140.0));
    return bowlDepthMeters * exp(-0.5 * dot(scaledOffset, scaledOffset));
}

// Smooth macro watershed divide skeleton (zero high-frequency noise) with weighty, broad ridge bases and deeply tucked
// sub-spur roots blended generously so zero X-blade pinching or horizontal root-cap seams can form.
float evaluateDendriticMacroSkeletonMeters(float2 domainHorizontalMeters, out float2 warpedMetersOut,
                                           out float broadShoulderWeightOut, out float troughCorridorMaskOut,
                                           out float outerSafetyMaskOut) {
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(2.3, -1.7), 2u, 1103u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(-3.9, 2.5), 2u, 2311u)) * 520.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Massive primary west-central massif: broad full-bodied asymmetric ridge spines converging naturally at
    //    (-980, -360) into a sharp pyramidal horn without thin crossed ribbons or a radial button cap.
    const float armWestSouthwest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-980.0, -360.0), float2(-4320.0, 1420.0), 440.0, 1690.0, 0.0, 1080.0, 1420.0, 1340.0,
        1620.0, 0.13, 62.0, 1.56, 0.94);
    const float armNorthNorthwest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-980.0, -360.0), float2(-2660.0, -4120.0), -440.0, 1640.0, 0.0, 1160.0, 1460.0, 960.0,
        1280.0, 0.13, 64.0, 1.58, 0.96);
    const float armSouthForelandSpine = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-980.0, -360.0), float2(-260.0, 4080.0), -500.0, 1560.0, 0.0, 1260.0, 1560.0, 1060.0,
        1380.0, 0.22, 92.0, 1.64, 0.96);
    const float armEastHornButtress = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-980.0, -360.0), float2(460.0, 520.0), -180.0, 1610.0, 0.0, 940.0, 1160.0, 980.0, 1200.0,
        0.12, 60.0, 1.60, 1.08);
    const float armHighColLink = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-720.0, -560.0), float2(1980.0, -1080.0), -340.0, 1140.0, 1020.0, 960.0, 1040.0, 1060.0,
        1040.0, 0.20, 98.0, 1.68, 1.00);

    // Broad interlocking supporting massif shoulders anchored deep inside their parent spines (zero root-cap crease).
    const float subSpurSouthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1860.0, 220.0), float2(-3280.0, 3660.0), 340.0, 1080.0, 0.0, 1080.0, 1340.0, 1120.0,
        1360.0, 0.22, 96.0, 1.68, 0.96);
    const float subSpurFarWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1680.0, -1340.0), float2(-4320.0, -2140.0), 280.0, 1120.0, 0.0, 1080.0, 1300.0, 1040.0,
        1260.0, 0.20, 92.0, 1.66, 0.96);
    const float subSpurSouthFootslope = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, 1340.0), float2(-2160.0, 4120.0), -220.0, 780.0, 0.0, 980.0, 1220.0, 1020.0,
        1260.0, 0.24, 104.0, 1.72, 0.98);
    const float subSpurNorthEastShoulder = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1240.0, -1180.0), float2(-120.0, -3740.0), 260.0, 1040.0, 0.0, 1020.0, 1240.0, 980.0,
        1200.0, 0.20, 90.0, 1.68, 0.98);

    float primaryHornMeters = evaluateSmoothMaximumZeroPreserving(armWestSouthwest, armNorthNorthwest, 168.0);
    primaryHornMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, armEastHornButtress, 175.0);
    primaryHornMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, armSouthForelandSpine, 195.0);
    float primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, subSpurSouthWest, 240.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurFarWest, 240.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurSouthFootslope, 230.0);
    primarySkeletonMeters =
        evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurNorthEastShoulder, 235.0);

    // 2. Massive subordinate east-northeast massif complex with crisp converging high-relief ridge summit.
    const float armEastSoutheast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2060.0, -1060.0), float2(4360.0, 1580.0), 380.0, 1380.0, 0.0, 1100.0, 1380.0, 1000.0,
        1240.0, 0.10, 56.0, 1.60, 0.96);
    const float armNorthNortheast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2060.0, -1060.0), float2(1420.0, -4080.0), 340.0, 1340.0, 0.0, 1020.0, 1280.0, 1060.0,
        1320.0, 0.10, 54.0, 1.60, 0.98);
    const float armEastTroughWall = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2060.0, -1060.0), float2(2880.0, 3160.0), -340.0, 1260.0, 0.0, 980.0, 1260.0, 1100.0,
        1360.0, 0.16, 74.0, 1.64, 0.98);
    const float subSpurNorthEastFootslope = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2360.0, -1280.0), float2(4280.0, -2960.0), -240.0, 820.0, 0.0, 960.0, 1180.0, 980.0,
        1200.0, 0.22, 96.0, 1.72, 0.98);

    float secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(armEastSoutheast, armNorthNortheast, 175.0);
    secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, armEastTroughWall, 185.0);
    secondarySkeletonMeters =
        evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, subSpurNorthEastFootslope, 220.0);

    float skeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, secondarySkeletonMeters, 220.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, armHighColLink * 0.78, 215.0);

    // Restrained concave headwall bowls add sweeping cirque face curvature without hollowing out the massif core.
    const float eastBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-120.0, -1120.0), float2(640.0, 580.0), 105.0);
    const float southEastBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-180.0, 840.0), float2(620.0, 660.0), 115.0);
    const float northWestBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-2360.0, -1240.0), float2(680.0, 620.0), 90.0);
    const float combinedBowlCutMeters = eastBowlMeters + southEastBowlMeters + northWestBowlMeters;
    const float safeBowlCutMeters = evaluateSmoothMinimum(combinedBowlCutMeters, skeletonMeters * 0.22, 95.0);
    skeletonMeters = max(skeletonMeters - max(safeBowlCutMeters, 0.0), 0.0);

    // Wide open sweeping central-south erosional trough carving cleanly out to the southeast plain.
    float mainTroughProgress = 0.0;
    const float mainTroughDistance = evaluateCurvedPathDistanceMeters(
        warpedMeters, float2(540.0, -1650.0), float2(1380.0, 4680.0), -520.0, 220.0, mainTroughProgress);
    const float mainTroughHalfWidth = lerp(490.0, 1340.0, smoothstep(0.0, 1.0, mainTroughProgress));
    const float passKeepWeight = exp(-pow(mainTroughProgress / 0.16, 2.0)) * 0.48;
    const float mainTroughCarve =
        (1.0 - smoothstep(mainTroughHalfWidth * 0.28, mainTroughHalfWidth * 1.28, mainTroughDistance)) *
        (1.0 - passKeepWeight);

    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4620.0, 4960.0, edgeDistance);
    const float troughOpenedSkeletonMeters = skeletonMeters * (1.0 - 0.78 * mainTroughCarve) * outerSafetyMask;

    const float hornConfluenceZone = smoothstep(1060.0, 1520.0, primaryHornMeters);
    const float broadShoulderWeight = saturate(
        smoothstep(340.0, 860.0, max(subSpurSouthWest, subSpurSouthFootslope)) * (1.0 - hornConfluenceZone) * 0.35);

    warpedMetersOut = warpedMeters;
    broadShoulderWeightOut = broadShoulderWeight;
    troughCorridorMaskOut = mainTroughCarve;
    outerSafetyMaskOut = outerSafetyMask;
    return troughOpenedSkeletonMeters;
}

float evaluateDendriticStructuralFieldMeters(float2 domainHorizontalMeters, float troughOpenedSkeletonMeters,
                                             float2 warpedMeters, float broadShoulderWeight, float troughCorridorMask,
                                             float outerSafetyMask) {
    const float adaptiveRidgeBevel = lerp(0.20, 0.32, broadShoulderWeight);
    const float adaptiveRidgeBlend = lerp(0.82, 0.58, broadShoulderWeight);
    const float3 erodedMassif = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(620.0, -410.0), 1.0 / 2350.0, 5u, 1.94, 0.48, adaptiveRidgeBevel, adaptiveRidgeBlend,
        0.16, 0.82, 7417u);

    // Gentle broad structural tilt without abrupt horizontal notch bands across the front summit spur.
    const float tiltedSlabAxis = (warpedMeters.x * 0.78 + warpedMeters.y * 0.62) * 0.00058;
    const float tiltedSlabCross = (-warpedMeters.x * 0.62 + warpedMeters.y * 0.78) * 0.00038;
    const float macroSlabWave =
        evaluateSimplexNoiseWithGradient2D(float2(tiltedSlabAxis, tiltedSlabCross) + float2(2.1, -1.3), 9311u).x;
    const float asymmetricPlaneLift =
        macroSlabWave * 30.0 * smoothstep(420.0, 1180.0, troughOpenedSkeletonMeters) *
        (1.0 - 0.45 * broadShoulderWeight);

    // Strictly monotonic concave pediment lift (zero non-monotonic contour band -> zero dark horizontal slope crease).
    const float monotonicPedimentMeters =
        68.0 * pow(smoothstep(0.0, 620.0, troughOpenedSkeletonMeters), 1.45) * (1.0 - 0.55 * troughCorridorMask) *
        outerSafetyMask;

    const float sculptedSkeletonMeters =
        troughOpenedSkeletonMeters * lerp(0.84, 1.18, erodedMassif.x) + asymmetricPlaneLift + monotonicPedimentMeters;

    return 48.0 + max(sculptedSkeletonMeters, 0.0);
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

    const float probeStepMeters = 175.0;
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
    const float crownConvexityTaper = 1.0 - smoothstep(0.10, 0.58, -macroCurvatureNormalized);

    const float baseElevationMeters = evaluateDendriticStructuralFieldMeters(
        domainHorizontalMeters, centerSkeletonMeters, warpedMeters, broadShoulderWeight, troughCorridorMask,
        outerSafetyMask);
    const float baseReliefMeters = max(baseElevationMeters - 48.0, 0.0);
    const float footprintMask = smoothstep(28.0, 420.0, centerSkeletonMeters);

    // Bold Swisstopo Meso multifractal (115..720 m, 4 clean sculptural octaves, zero fine sandpaper fuzz) builds
    // unmistakable rocky buttress ribs and converging catchment bowls feeding the GPU hydraulic couloir erosion pass.
    const float primaryMesoMeters = evaluateSlopeModulatedMesoTurbulenceMeters(
        warpedMeters, macroGradient, 720.0, 4u, 0.78, 0.32, 0.76, 0.14, 0.42, 88.0, 15101u);

    const float primaryChuteIncision =
        evaluateFlowAlignedConcaveChute2D(domainHorizontalMeters, macroGradient, 360.0, 1.95, 1.48, 10111u);
    const float secondaryChuteIncision =
        evaluateFlowAlignedConcaveChute2D(domainHorizontalMeters + float2(190.0, -230.0), macroGradient, 200.0, 1.85,
                                          1.55, 11887u);
    const float erosionFlankGate = smoothstep(0.20, 0.52, macroSlopeMagnitude) *
                                   smoothstep(150.0, 480.0, baseReliefMeters) *
                                   (1.0 - 0.34 * broadShoulderWeight) * crownConvexityTaper *
                                   smoothstep(0.05, 0.26, footprintMask);
    const float steepHeadwallBoost = smoothstep(0.44, 0.80, macroSlopeMagnitude);
    const float chuteCutMeters =
        (primaryChuteIncision * lerp(46.0, 74.0, steepHeadwallBoost) +
         secondaryChuteIncision * lerp(18.0, 32.0, steepHeadwallBoost)) *
        erosionFlankGate;

    const float mesoSupportMask = smoothstep(75.0, 300.0, baseReliefMeters) * outerSafetyMask;
    const float finalElevationMeters =
        max(baseElevationMeters + primaryMesoMeters * mesoSupportMask - chuteCutMeters, 48.0);

    const float rockExposure = saturate(
        smoothstep(0.28, 0.62, macroSlopeMagnitude) * smoothstep(220.0, 580.0, baseReliefMeters) *
        (1.0 - 0.35 * broadShoulderWeight));
    const float chuteIncisionMask = saturate(primaryChuteIncision * erosionFlankGate);
    const float dipVariation = evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00022, 12743u).x;

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(rockExposure * 0.80 + chuteIncisionMask * 0.28);
    incisionMaskOut = chuteIncisionMask;
    dipTangentOut = lerp(0.55, 0.88, dipVariation * 0.5 + 0.5);
}
