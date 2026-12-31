// Regime 1: Broad diffusively eroded upland massif — sweeping wide rounded convex ridgeways, spacious elevated
// upland shoulders, radiating broad spurs separated by organic open concave headwater troughs (zero crater lips,
// zero flat floor seams), one proud broad-based rounded-pyramidal culmination dome, and clean downslope
// fluvial/solifluction rills on flanks. Strictly physical-geometric mechanisms — zero Voronoi, zero named entities.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateDiffusiveUplandBaseMeters(float2 domainHorizontalMeters, out float culminationMaskOut,
                                        out float footprintMaskOut) {
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00018 + float2(-2.1, 3.7), 2u, 13411u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00018 + float2(4.5, -2.8), 2u, 14557u)) * 520.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Sweeping broad arched main upland ridgeway (wide rounded convex walkable crest belt).
    const float mainWestRidgeway = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(720.0, -520.0), float2(-4180.0, 240.0), -560.0, 1270.0, 0.0, 1620.0, 1480.0, 1520.0,
        1380.0, 0.36, 320.0, 1.82, 0.94);
    const float mainEastRidgeway = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(720.0, -520.0), float2(4220.0, 880.0), 420.0, 1220.0, 0.0, 1480.0, 1360.0, 1420.0,
        1300.0, 0.34, 290.0, 1.84, 0.94);

    // 2. Radiating broad rounded secondary spurs framing organic open headwater troughs.
    const float spurSouthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1860.0, -240.0), float2(-3460.0, 3680.0), 460.0, 1140.0, 0.0, 1240.0, 1360.0, 1180.0,
        1300.0, 0.32, 250.0, 1.86, 0.92);
    const float spurSouthCentral = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-240.0, -320.0), float2(-760.0, 3860.0), -360.0, 1160.0, 0.0, 1180.0, 1320.0, 1120.0,
        1260.0, 0.32, 250.0, 1.86, 0.94);
    const float spurSouthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1880.0, -160.0), float2(3320.0, 3480.0), 340.0, 1110.0, 0.0, 1140.0, 1280.0, 1240.0,
        1360.0, 0.30, 235.0, 1.86, 0.96);
    const float spurNorthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2160.0, -620.0), float2(-3040.0, -3880.0), -320.0, 1080.0, 0.0, 1200.0, 1340.0, 1140.0,
        1260.0, 0.32, 245.0, 1.86, 0.92);
    const float spurNorthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(1180.0, -740.0), float2(2380.0, -3860.0), 290.0, 1050.0, 0.0, 1160.0, 1300.0, 1200.0,
        1320.0, 0.32, 245.0, 1.86, 0.94);

    float skeletonMeters = evaluateSmoothMaximumZeroPreserving(mainWestRidgeway, mainEastRidgeway, 230.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthWest, 195.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthCentral, 195.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurSouthEast, 195.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurNorthWest, 195.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, spurNorthEast, 195.0);

    // 3. Diffusive 4-octave Simplex rolling upland relief adds organic rounded hills, saddles, and footslope swells.
    const float3 rollingUplands = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-520.0, 380.0), 1.0 / 2600.0, 4u, 1.95, 0.49, 0.44, 0.46, 0.10, 0.55, 16333u);

    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4620.0, 4960.0, edgeDistance);
    const float modulatedSkeletonMeters =
        skeletonMeters * lerp(0.80, 1.20, rollingUplands.x) * outerSafetyMask;

    // Gentle convex upland cap around ~1,240-1,320 m so broad walkable ridgeways sweep cleanly below the main dome.
    const float plateauCappedMeters =
        evaluateSmoothMinimum(modulatedSkeletonMeters, 1265.0 + (rollingUplands.x - 0.5) * 155.0, 250.0);

    // 4. Proud broad-based rounded-pyramidal primary culmination dome rising ~370 m above the eastern upland shoulder.
    const float2 culminationCenterMeters = float2(1020.0, -560.0);
    const float2 culminationDeltaMeters = warpedMeters - culminationCenterMeters;
    const float culminationAngle = atan2(culminationDeltaMeters.y, culminationDeltaMeters.x);
    const float threeRibFactor = 1.0 + 0.12 * cos(culminationAngle * 3.0 + 0.42);
    const float culminationNormalizedRadius = length(culminationDeltaMeters) / (1680.0 * threeRibFactor);
    const float culminationRoundedRadius = evaluateBeveledAbsolute(culminationNormalizedRadius, 0.11);
    const float culminationBoostMeters =
        460.0 * pow(saturate(1.0 - culminationRoundedRadius), 1.66) * outerSafetyMask;

    culminationMaskOut = smoothstep(0.08, 0.65, saturate(1.0 - culminationNormalizedRadius));
    footprintMaskOut = smoothstep(25.0, 440.0, modulatedSkeletonMeters);
    return 48.0 + max(plateauCappedMeters + culminationBoostMeters, 0.0);
}

// Smooth C-infinity concave parabolic/Gaussian open headwater trough carved organically downslope between broad
// radiating spurs — zero flat-floor wedge clamps, zero raised horseshoe crater lips, zero longitudinal seams!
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

    // Smooth concave bell cross-section (C-infinity round parabolic bottom — NEVER a flat wedge floor or sharp lip!).
    const float lateralRatio = signedLateralMeters / effectiveHalfWidthMeters;
    const float concaveCrossProfile = exp(-0.5 * lateralRatio * lateralRatio * 1.45);

    // Smooth concave longitudinal headwater onset: opens gently from upper headwall and fades cleanly at lowland mouth.
    const float headOnset = smoothstep(-headFadeLengthMeters * 0.65, headFadeLengthMeters, alongMeters);
    const float mouthFade = 1.0 - smoothstep(0.76, 1.06, alongMeters / troughLengthMeters);
    const float longitudinalEnvelope = headOnset * mouthFade;

    // Peak carving occurs in the upper-mid headwater amphitheater and shallows smoothly as the trough meets the plain.
    const float longitudinalDepthProfile = lerp(1.0, 0.42, pow(clampedFraction, 0.72));
    const float incisionWeight = concaveCrossProfile * longitudinalEnvelope;
    incisionStrengthOut = incisionWeight;
    return maximumIncisionDepthMeters * incisionWeight * longitudinalDepthProfile;
}

float evaluateCarvedDiffusiveUplandMeters(float2 domainHorizontalMeters, float2 troughWarpMeters,
                                          out float culminationMaskOut, out float footprintMaskOut,
                                          out float headwaterIncisionOut) {
    const float2 warpedMeters = domainHorizontalMeters + troughWarpMeters;
    const float uncarvedMeters =
        evaluateDiffusiveUplandBaseMeters(domainHorizontalMeters, culminationMaskOut, footprintMaskOut);
    const float reliefAbovePlainMeters = max(uncarvedMeters - 48.0, 0.0);

    // 3 natural shallow-to-moderate concave headwater troughs nestled cleanly between the broad radiating spurs:
    // 1) Main south-southeast headwater trough sweeping smoothly down from the culmination flank to the open plain.
    float mainIncision = 0.0;
    const float mainCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        warpedMeters, float2(720.0, 120.0), float2(1460.0, 4480.0), -260.0, 460.0, 920.0, 520.0, 390.0, mainIncision);
    // 2) North-facing upper headwater trough opening smoothly northward between the northern broad ridges.
    float northIncision = 0.0;
    const float northCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        warpedMeters, float2(-1180.0, -960.0), float2(-540.0, -4380.0), 220.0, 420.0, 820.0, 480.0, 340.0,
        northIncision);
    // 3) Gentle southwest headwater hollow draining between the southwest and south-central broad spurs.
    float southWestIncision = 0.0;
    const float southWestCutMeters = evaluateSmoothConcaveHeadwaterCutMeters(
        warpedMeters, float2(-1160.0, 520.0), float2(-2240.0, 4250.0), 240.0, 440.0, 860.0, 560.0, 260.0,
        southWestIncision);

    const float combinedCutMeters = mainCutMeters + northCutMeters + southWestCutMeters;
    // Scale cut smoothly by available local relief so troughs flatten naturally onto the 48 m plain without dipping below.
    const float maxSafeCutMeters = reliefAbovePlainMeters * 0.68;
    const float clampedCutMeters = evaluateSmoothMinimum(combinedCutMeters, maxSafeCutMeters, 95.0);

    headwaterIncisionOut = saturate(max(mainIncision, max(northIncision, southWestIncision * 0.75)));
    return 48.0 + max(reliefAbovePlainMeters - max(clampedCutMeters, 0.0), 0.0);
}

void evaluateDiffusiveUplandMassif(float2 domainHorizontalMeters, out float elevationMetersOut,
                                   out float rockExposureOut, out float structuralSharpnessOut,
                                   out float incisionMaskOut, out float dipTangentOut) {
    const float2 troughWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(1.7, -3.1), 2u, 19231u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(-2.9, 4.2), 2u, 20117u)) * 280.0;

    float culminationMask = 0.0;
    float footprintMask = 0.0;
    float headwaterIncision = 0.0;
    const float carvedMeters = evaluateCarvedDiffusiveUplandMeters(
        domainHorizontalMeters, troughWarpMeters, culminationMask, footprintMask, headwaterIncision);

    const float probeStepMeters = 52.0;
    float unusedCulmination = 0.0;
    float unusedFootprint = 0.0;
    float unusedIncision = 0.0;
    const float eastCarved = evaluateCarvedDiffusiveUplandMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), troughWarpMeters, unusedCulmination, unusedFootprint,
        unusedIncision);
    const float southCarved = evaluateCarvedDiffusiveUplandMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), troughWarpMeters, unusedCulmination, unusedFootprint,
        unusedIncision);

    const float2 carvedGradient =
        float2(eastCarved - carvedMeters, southCarved - carvedMeters) / probeStepMeters;
    const float slopeMagnitude = length(carvedGradient);

    // Clean, sweeping downslope fluvial / solifluction rills and broad flank swales give authentic readable micro-relief
    // on slopes and headwalls while keeping broad ridgeways smooth and zero high-frequency goosebumps!
    const float broadSwaleWave =
        evaluateDownhillGullyErosion2D(domainHorizontalMeters, carvedGradient, 560.0, 6.2831853 / 540.0, 21107u);
    const float downslopeRillWave =
        evaluateDownhillGullyErosion2D(domainHorizontalMeters, carvedGradient, 240.0, 6.2831853 / 230.0, 22303u);

    const float reliefAbovePlain = max(carvedMeters - 48.0, 0.0);
    const float headwallSteepMask =
        smoothstep(0.36, 0.72, slopeMagnitude) * smoothstep(0.18, 0.65, headwaterIncision) *
        smoothstep(240.0, 560.0, reliefAbovePlain);
    const float generalFlankRillMask =
        smoothstep(0.14, 0.42, slopeMagnitude) * smoothstep(110.0, 440.0, reliefAbovePlain) * footprintMask;

    const float rillSculptMeters =
        broadSwaleWave * 24.0 * generalFlankRillMask +
        downslopeRillWave * (9.5 * generalFlankRillMask + 15.0 * headwallSteepMask);
    const float finalElevationMeters = max(carvedMeters + rillSculptMeters, 48.0);

    const float rockExposure = saturate(
        max(smoothstep(0.42, 0.76, slopeMagnitude),
            culminationMask * smoothstep(0.28, 0.56, slopeMagnitude) * 0.68));

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(headwallSteepMask * 0.78 + rockExposure * 0.44);
    incisionMaskOut = saturate(headwaterIncision * 0.65);
    dipTangentOut = 0.42;
}
