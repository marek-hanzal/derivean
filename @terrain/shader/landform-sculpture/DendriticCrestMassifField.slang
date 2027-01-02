// Regime 0: Massive broad high-relief asymmetric dendritic crest massif — one sinuous asymmetric primary watershed
// divide with staggered 3-ridge Y-junctions (zero central 4-way X-crossing, zero flat-topped ridge shelves, zero
// high-altitude end-cap seams), weighty continuous 26-44 deg concave massif flanks fanning into non-parallel radial
// spurs (distinct azimuths across 360 deg), and multi-scale oblique dipping lithologic ribs + conjugate shear
// corridors + Meso multifractal buttresses seeding sinuous Y-branching GPU hydraulic-thermal erosion without vertical
// drapery curtains. Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateConcaveSectorBowlMeters(float2 warpedMeters, float2 bowlCenterMeters, float2 bowlRadiiMeters,
                                      float bowlDepthMeters) {
    const float2 scaledOffset = (warpedMeters - bowlCenterMeters) / max(bowlRadiiMeters, float2(140.0, 140.0));
    return bowlDepthMeters * exp(-0.5 * dot(scaledOffset, scaledOffset));
}

// Smooth macro watershed divide skeleton (zero high-frequency noise): ONE continuous sinuous primary divide sweeping
// W -> Hero 3-ridge Y-horn -> curving NNE -> sculpted saddle col -> East 3-ridge Y-horn -> ESE, with zero flat
// plateau shoulders (shoulderWidthRatio == 0..0.02) and broad concave flanks (flankConcavity 1.40..1.50).
float evaluateDendriticMacroSkeletonMeters(float2 domainHorizontalMeters, out float2 warpedMetersOut,
                                           out float troughCorridorMaskOut, out float outerSafetyMaskOut) {
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(2.3, -1.7), 2u, 1103u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(-3.9, 2.5), 2u, 2311u)) * 420.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Hero Summit 3-ridge asymmetric Y-confluence at (-1420, -180): crisp converging arêtes (zero flat tabletop
    //    shoulder!) sloping continuously at 28-44 deg down to broad interlocking bases (zero 4-way X-crossing).
    const float divideWestArm = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1420.0, -180.0), float2(-4540.0, 260.0), 360.0, 1740.0, 0.0, 1620.0, 1920.0, 1760.0,
        2040.0, 0.0, 48.0, 1.42, 0.94);
    const float divideNorthArm = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1420.0, -180.0), float2(-1720.0, -4180.0), 540.0, 1720.0, 0.0, 1640.0, 1940.0, 1560.0,
        1840.0, 0.0, 50.0, 1.44, 0.94);
    const float divideSouthEastArm = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1420.0, -180.0), float2(380.0, 3960.0), -540.0, 1690.0, 0.0, 1660.0, 1940.0, 1740.0,
        2020.0, 0.0, 52.0, 1.44, 0.96);

    // 2. Staggered non-parallel radial branching spurs off the western massif (all rooted 1,250..1,850 m away from
    //    the Hero horn and separated from each other so EVERY junction is strictly T/Y and ZERO spurs run parallel).
    const float spurNorthWestButtress = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1340.0, -1520.0), float2(-4220.0, -3040.0), 320.0, 1290.0, 0.0, 1360.0, 1660.0, 1420.0,
        1720.0, 0.0, 56.0, 1.46, 0.96);
    const float spurSouthWestShoulder = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2560.0, 120.0), float2(-4060.0, 2760.0), 300.0, 1180.0, 0.0, 1320.0, 1620.0, 1380.0,
        1680.0, 0.0, 56.0, 1.46, 0.96);
    const float spurFarWestButtress = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-3080.0, 140.0), float2(-4340.0, -1680.0), -200.0, 860.0, 0.0, 1020.0, 1280.0, 1080.0,
        1340.0, 0.0, 62.0, 1.48, 0.98);
    const float spurSouthCentralTransverse = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-240.0, 1340.0), float2(-2760.0, 2940.0), -260.0, 1100.0, 0.0, 1260.0, 1560.0, 1320.0,
        1620.0, 0.0, 58.0, 1.46, 0.96);

    float primaryHornMeters = evaluateSmoothMaximumZeroPreserving(divideWestArm, divideNorthArm, 185.0);
    primaryHornMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, divideSouthEastArm, 195.0);
    float primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primaryHornMeters, spurNorthWestButtress, 235.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, spurSouthWestShoulder, 245.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, spurFarWestButtress, 220.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, spurSouthCentralTransverse, 245.0);

    // 3. Sculpted High Col Saddle anchored deeply inside divideNorthArm (-1220, -1960) and East Peak (2080, -1120)
    //    with crisp saddle crest (zero flat tabletop bridge!) and broad concave flanking walls.
    const float divideHighColBridge = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1220.0, -1960.0), float2(2080.0, -1120.0), -460.0, 1040.0, 1020.0, 1460.0, 1520.0, 1520.0,
        1540.0, 0.02, 78.0, 1.50, 1.00);

    // 4. Staggered Eastern Sub-Massif 3-ridge Y-confluence at (2080, -1120) with offset non-parallel branching spurs.
    const float armEastNorthCrest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2080.0, -1120.0), float2(3480.0, -4080.0), -360.0, 1450.0, 0.0, 1420.0, 1720.0, 1520.0,
        1820.0, 0.0, 48.0, 1.44, 0.96);
    const float armEastSoutheastCrest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2080.0, -1120.0), float2(4580.0, 1280.0), -280.0, 1460.0, 0.0, 1520.0, 1820.0, 1420.0,
        1720.0, 0.0, 48.0, 1.44, 0.96);
    const float armEastValleyWall = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2840.0, -240.0), float2(2380.0, 3440.0), -540.0, 1240.0, 0.0, 1500.0, 1800.0, 1540.0,
        1840.0, 0.0, 56.0, 1.46, 0.98);
    const float spurNorthEastFlank = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2580.0, -2220.0), float2(4460.0, -2480.0), 220.0, 880.0, 0.0, 1040.0, 1300.0, 1080.0,
        1340.0, 0.0, 64.0, 1.48, 0.98);
    const float spurEastLowerButtress = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(3040.0, 1240.0), float2(4420.0, 2940.0), 220.0, 920.0, 0.0, 1060.0, 1340.0, 1100.0,
        1380.0, 0.0, 62.0, 1.48, 0.98);

    float secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(armEastNorthCrest, armEastSoutheastCrest, 185.0);
    secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, armEastValleyWall, 225.0);
    secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, spurNorthEastFlank, 215.0);
    secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, spurEastLowerButtress, 215.0);

    float skeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, secondarySkeletonMeters, 235.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, divideHighColBridge * 0.84, 240.0);

    // Restrained asymmetric concave headwall bowls add sweeping amphitheater curvature without hollowing the core.
    const float northCentralBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(480.0, -1080.0), float2(680.0, 620.0), 95.0);
    const float southWestBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-1860.0, 1120.0), float2(640.0, 620.0), 85.0);
    const float northWestBowlMeters =
        evaluateConcaveSectorBowlMeters(warpedMeters, float2(-2480.0, -1240.0), float2(660.0, 600.0), 80.0);
    const float combinedBowlCutMeters = northCentralBowlMeters + southWestBowlMeters + northWestBowlMeters;
    const float safeBowlCutMeters = evaluateSmoothMinimum(combinedBowlCutMeters, skeletonMeters * 0.16, 95.0);
    skeletonMeters = max(skeletonMeters - max(safeBowlCutMeters, 0.0), 0.0);

    // Sweeping sinuous central-south valley opening smoothly from below the high col out to the southeast plain
    // while keeping broad concave flanking slopes instead of vertical cliff walls.
    float mainTroughProgress = 0.0;
    const float mainTroughDistance = evaluateCurvedPathDistanceMeters(
        warpedMeters, float2(780.0, -1680.0), float2(1420.0, 4680.0), -540.0, 240.0, mainTroughProgress);
    const float mainTroughHalfWidth = lerp(460.0, 1280.0, smoothstep(0.0, 1.0, mainTroughProgress));
    const float passRatio = mainTroughProgress / 0.18;
    const float passKeepWeight = exp(-(passRatio * passRatio)) * 0.52;
    const float mainTroughCarve =
        (1.0 - smoothstep(mainTroughHalfWidth * 0.20, mainTroughHalfWidth * 1.48, mainTroughDistance)) *
        (1.0 - passKeepWeight);

    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4620.0, 4960.0, edgeDistance);
    const float troughOpenedSkeletonMeters = skeletonMeters * (1.0 - 0.54 * mainTroughCarve) * outerSafetyMask;

    warpedMetersOut = warpedMeters;
    troughCorridorMaskOut = mainTroughCarve;
    outerSafetyMaskOut = outerSafetyMask;
    return troughOpenedSkeletonMeters;
}

// Multi-scale oblique dipping lithologic ribs (280..750 m) + conjugate shear corridors matched via shared bedrock
// fabric signals to the GPU erosion pass so EVERY flank breaks into asymmetric diagonal buttresses & Y-valleys.
float evaluateObliqueStructuralReliefMeters(float2 domainHorizontalMeters, float skeletonElevationMeters,
                                            float flankSlopeMagnitude) {
    const float3 fabricSignals =
        evaluateObliqueBedrockFabricSignals(domainHorizontalMeters, skeletonElevationMeters, 0.15, 2.0);
    const float resistantRibSignal = fabricSignals.x * 0.62 + fabricSignals.y * 0.38;
    const float flankGate =
        smoothstep(0.14, 0.42, flankSlopeMagnitude) * smoothstep(110.0, 380.0, skeletonElevationMeters);
    return (resistantRibSignal * 68.0 - fabricSignals.z * 72.0) * flankGate;
}

float evaluateDendriticStructuralFieldMeters(float2 domainHorizontalMeters, float troughOpenedSkeletonMeters,
                                             float2 warpedMeters, float troughCorridorMask, float outerSafetyMask) {
    const float3 erodedMassif = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(620.0, -410.0), 1.0 / 2100.0, 5u, 1.94, 0.50, 0.20, 0.80, 0.22, 0.74, 7417u);

    // Strictly monotonic concave pediment lift feathers massif bases smoothly into the plain (zero cliff-foot crease).
    const float monotonicPedimentMeters =
        72.0 * evaluateSafeLandformNonNegativePower(smoothstep(0.0, 740.0, troughOpenedSkeletonMeters), 1.52) *
        (1.0 - 0.44 * troughCorridorMask) *
        outerSafetyMask;

    const float sculptedSkeletonMeters =
        troughOpenedSkeletonMeters * lerp(0.84, 1.18, erodedMassif.x) + monotonicPedimentMeters;

    return 48.0 + max(sculptedSkeletonMeters, 0.0);
}

void evaluateDendriticCrestMassif(float2 domainHorizontalMeters, out float elevationMetersOut,
                                  out float rockExposureOut, out float structuralSharpnessOut,
                                  out float incisionMaskOut, out float dipTangentOut) {
    float2 warpedMeters = float2(0.0, 0.0);
    float troughCorridorMask = 0.0;
    float outerSafetyMask = 0.0;
    const float centerSkeletonMeters = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters, warpedMeters, troughCorridorMask, outerSafetyMask);

    const float probeStepMeters = 175.0;
    float2 unusedWarp = float2(0.0, 0.0);
    float unusedTrough = 0.0;
    float unusedSafety = 0.0;
    const float eastSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), unusedWarp, unusedTrough, unusedSafety);
    const float westSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters - float2(probeStepMeters, 0.0), unusedWarp, unusedTrough, unusedSafety);
    const float southSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), unusedWarp, unusedTrough, unusedSafety);
    const float northSkeleton = evaluateDendriticMacroSkeletonMeters(
        domainHorizontalMeters - float2(0.0, probeStepMeters), unusedWarp, unusedTrough, unusedSafety);

    const float2 macroGradient =
        float2(eastSkeleton - westSkeleton, southSkeleton - northSkeleton) / (2.0 * probeStepMeters);
    const float macroSlopeMagnitude = length(macroGradient);
    const float macroCurvatureNormalized =
        (eastSkeleton + westSkeleton + southSkeleton + northSkeleton - 4.0 * centerSkeletonMeters) / probeStepMeters;
    const float razorCrestTaper = 1.0 - smoothstep(0.36, 0.85, -macroCurvatureNormalized);

    const float baseElevationMeters = evaluateDendriticStructuralFieldMeters(
        domainHorizontalMeters, centerSkeletonMeters, warpedMeters, troughCorridorMask, outerSafetyMask);
    const float baseReliefMeters = max(baseElevationMeters - 48.0, 0.0);

    // Sculptural Meso multifractal (95..640 m, 4 clean octaves) + matched multi-scale oblique dipping lithologic ribs
    // & conjugate shear corridors build bold asymmetric rock buttresses & converging sub-basins across EVERY flank.
    const float primaryMesoMeters = evaluateSlopeModulatedMesoTurbulenceMeters(
        warpedMeters, macroGradient, 640.0, 4u, 0.80, 0.40, 0.58, 0.10, 0.32, 128.0, 15101u);
    const float obliqueStructuralMeters =
        evaluateObliqueStructuralReliefMeters(domainHorizontalMeters, baseReliefMeters, macroSlopeMagnitude) *
        razorCrestTaper;

    const float mesoSupportMask = smoothstep(58.0, 250.0, baseReliefMeters) * outerSafetyMask;
    const float finalElevationMeters =
        max(baseElevationMeters + (primaryMesoMeters + obliqueStructuralMeters) * mesoSupportMask, 48.0);

    const float rockExposure =
        saturate(smoothstep(0.24, 0.58, macroSlopeMagnitude) * smoothstep(200.0, 540.0, baseReliefMeters));
    const float dipVariation = evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00022, 12743u).x;

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(rockExposure * 0.85);
    incisionMaskOut = saturate(smoothstep(0.30, 0.68, macroSlopeMagnitude) * 0.25);
    dipTangentOut = lerp(0.55, 0.88, dipVariation * 0.5 + 0.5);
}
