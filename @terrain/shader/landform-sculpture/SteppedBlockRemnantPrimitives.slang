// Standalone erosional remnant monolith towers for Regime 2: unified silky-smooth asymmetric windward/leeward talus
// aprons & sweeping wind-drifted debris tails (ZERO circular skirts, ZERO octopus star folds!), crowned by crisp,
// angular, horizontally stratified & vertically fractured rock bastions (ZERO crown ledge slit!). Strictly <= 250 lines.
#pragma once

#include "landform-sculpture/SteppedBlockStrataPrimitives.slang"

float evaluateFacetedRockColumnNorm(float2 localMeters, float2 semiAxesMeters, float asymmetryPhase) {
    const float2 scaled = localMeters / max(semiAxesMeters, float2(26.0, 26.0));
    const float phaseSine = sin(asymmetryPhase);
    const float phaseCosine = cos(asymmetryPhase);
    const float planeEast = scaled.x * 0.98 + scaled.y * 0.20;
    const float planeWest = -scaled.x * 0.90 + scaled.y * 0.43;
    const float planeSouth = scaled.x * 0.26 + scaled.y * 0.96;
    const float planeNorth = -scaled.x * 0.36 - scaled.y * 0.93;
    const float planeObliqueFirst = scaled.x * 0.74 - scaled.y * 0.67 + 0.16 * phaseSine;
    const float planeObliqueSecond = -scaled.x * 0.66 + scaled.y * 0.75 + 0.14 * phaseCosine;

    const float cardinalMax = evaluateSmoothMaximum(
        evaluateSmoothMaximum(planeEast, planeWest, 0.070),
        evaluateSmoothMaximum(planeSouth, planeNorth, 0.070), 0.070);
    const float obliqueMax = evaluateSmoothMaximum(planeObliqueFirst, planeObliqueSecond, 0.080);
    return max(evaluateSmoothMaximum(cardinalMax, obliqueMax, 0.070), 0.0);
}

float evaluateFacetedTowerProfile(float columnNorm, float outerTransitionRatio, float strataBandCount,
                                  float strataPhaseShift, out float wallBandOut, out float browBandOut) {
    const float safeOuter = max(outerTransitionRatio, 1.28);
    const float normalizedDistance = saturate((columnNorm - 1.0) / (safeOuter - 1.0));
    const float rise =
        evaluateMonotonicStratifiedWallRise(1.0 - normalizedDistance, strataBandCount, strataPhaseShift, 0.56);
    wallBandOut = saturate(smoothstep(0.18, 0.44, rise) * (1.0 - smoothstep(0.76, 0.94, rise)) * 1.35);
    browBandOut = saturate(smoothstep(0.14, 0.40, rise) * (1.0 - smoothstep(0.96, 1.0, rise)) +
                           smoothstep(0.64, 0.92, columnNorm) * (1.0 - smoothstep(1.06, 1.30, columnNorm)));
    return rise;
}

// Unified C2-smooth asymmetric windward/leeward teardrop talus apron + sweeping wind-drifted lee tail + subtle broad
// organic rockfall bulges evaluated in one continuous directional metric (ZERO compass circle, ZERO octopus folds!).
float evaluateAsymmetricTalusApronMeters(float2 domainHorizontalMeters, float2 pedestalDeltaLocal,
                                         float2 pedestalAxesMeters, float2 driftDirectionUnit,
                                         float peakTalusHeightMeters, uint seedSalt) {
    const float2 crossDriftUnit = float2(-driftDirectionUnit.y, driftDirectionUnit.x);
    const float alongDrift = dot(pedestalDeltaLocal, driftDirectionUnit);
    const float crossDrift = dot(pedestalDeltaLocal, crossDriftUnit);

    const float baseRadiusMeters = 0.5 * (pedestalAxesMeters.x + pedestalAxesMeters.y);
    const float2 broadWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00052 + float2(1.9, -2.4), 2u, seedSalt ^ 0x5E19u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00052 + float2(-2.6, 3.1), 2u, seedSalt ^ 0x7C23u)) *
        (baseRadiusMeters * 0.16);
    const float warpedAlong = alongDrift + broadWarp.x;
    const float warpedCross = crossDrift + broadWarp.y;

    // Smooth teardrop elongation: compact steep windward rockfall skirt (~0.56x upwind) transitioning seamlessly into
    // a broad, gently curving, tapered leeward wind-drifted debris tail (~1.85x downwind)!
    const float downwindBlend = smoothstep(-baseRadiusMeters * 0.35, baseRadiusMeters * 0.45, warpedAlong);
    const float activeAlongScale = lerp(baseRadiusMeters * 0.58, baseRadiusMeters * 1.88, downwindBlend);
    const float leeProgress = saturate(warpedAlong / max(baseRadiusMeters * 1.85, 160.0));
    const float tailCurveShift = sin(leeProgress * 3.14159265) * baseRadiusMeters * 0.24;
    const float activeCrossScale =
        baseRadiusMeters * lerp(0.84, 0.42, evaluateSafeLandformNonNegativePower(leeProgress, 0.92));

    // Broad organic low-frequency irregular rockfall lobe swell (no sharp radial creases!).
    const float angleRadians = atan2(warpedCross - tailCurveShift, warpedAlong);
    const float broadScreeAsymmetry =
        1.0 + 0.16 * cos(angleRadians * 2.0 + 0.75) + 0.12 * sin(angleRadians * 3.0 - 0.65) +
        0.10 * evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00095 + float2(2.4, -3.1),
                                                  seedSalt ^ 0xA92Fu)
                   .x;
    const float2 normalizedTeardrop = float2(warpedAlong / max(activeAlongScale * broadScreeAsymmetry, 120.0),
                                             (warpedCross - tailCurveShift) /
                                                 max(activeCrossScale * broadScreeAsymmetry, 110.0));
    const float radialProgress = saturate(1.0 - length(normalizedTeardrop));
    const float gentleSurfaceUndulation =
        1.0 + 0.045 * evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00105 + float2(-1.4, 2.7), 2u,
                                                    seedSalt ^ 0xB351u) *
                  smoothstep(0.10, 0.52, radialProgress);
    return peakTalusHeightMeters * evaluateSafeLandformNonNegativePower(radialProgress, 2.15) * gentleSurfaceUndulation;
}

float evaluateSteppedRemnantMonolithMeters(float2 domainHorizontalMeters, float2 centerMeters, float rotationRadians,
                                           float2 capAxesMeters, float2 pedestalAxesMeters, float2 sideSpireOffsetMeters,
                                           float2 sideSpireAxesMeters, float2 crownStepShiftMeters,
                                           float2 spillDirectionUnit, float mainCapHeightMeters,
                                           float sideSpireHeightMeters, float talusApexRatio, float asymmetryPhase,
                                           uint seedSalt, out float wallBandOut, out float browBandOut) {
    wallBandOut = 0.0;
    browBandOut = 0.0;
    const float2 deltaMeters = domainHorizontalMeters - centerMeters;
    const float maximumBoundMeters =
        max(pedestalAxesMeters.x, pedestalAxesMeters.y) * 2.45 + length(sideSpireOffsetMeters) + 280.0;
    if (dot(deltaMeters, deltaMeters) > maximumBoundMeters * maximumBoundMeters) {
        return 0.0;
    }

    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);

    const float2 jointAxisA = float2(localMeters.x * 0.84 + localMeters.y * 0.54,
                                     -localMeters.x * 0.54 + localMeters.y * 0.84);
    const float2 jointAxisB = float2(localMeters.x * 0.34 - localMeters.y * 0.94,
                                     localMeters.x * 0.94 + localMeters.y * 0.34);
    const float jointRibSignal =
        evaluateSimplexNoiseWithGradient2D(jointAxisA * float2(0.0054, 0.0024) + float2(1.7, -2.4), seedSalt ^ 0x3197u)
                .x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(jointAxisB * float2(0.0048, 0.0021) + float2(-2.9, 1.8), seedSalt ^ 0x62B3u)
                .x *
            0.45;
    const float jointFissureA = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(jointAxisA * float2(0.0064, 0.0025) + float2(-1.3, 3.1), seedSalt ^ 0x94D1u)
            .x,
        0.15);
    const float jointFissureB = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(jointAxisB * float2(0.0058, 0.0023) + float2(2.6, -1.9), seedSalt ^ 0xC419u)
            .x,
        0.15);
    const float combinedJointFissure = saturate(max(jointFissureA, jointFissureB * 0.90));
    const float fractureRibDelta = jointRibSignal * 0.14 + combinedJointFissure * combinedJointFissure * 0.18;

    const float2 gentleTowerWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0017 + float2(2.3, -1.7), seedSalt).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0017 + float2(-3.1, 2.5), seedSalt ^ 0x4B2Du).x) *
        (min(capAxesMeters.x, capAxesMeters.y) * 0.19);
    const float2 warpedTowerLocal = localMeters + gentleTowerWarp;

    // 1. Unified asymmetric windward/leeward teardrop talus apron & leeward debris tail.
    const float2 pedestalCenterLocal = sideSpireOffsetMeters * 0.28;
    const float combinedTalusMeters = evaluateAsymmetricTalusApronMeters(
        domainHorizontalMeters, localMeters - pedestalCenterLocal, pedestalAxesMeters, spillDirectionUnit,
        mainCapHeightMeters * clamp(talusApexRatio, 0.70, 0.84), seedSalt);

    // 2. Angular, stepped, horizontally stratified main rock bastion + solidly seated upper caprock crown.
    const float strataPhase =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0005, seedSalt ^ 0x55B1u).x * 1.1;
    const float lowerBastionNorm =
        evaluateFacetedRockColumnNorm(warpedTowerLocal, capAxesMeters * float2(1.12, 1.08), asymmetryPhase) +
        fractureRibDelta;
    float lowerWallBand = 0.0;
    float lowerBrowBand = 0.0;
    const float wallTransitionRatio = 1.0 + 74.0 / max(min(capAxesMeters.x, capAxesMeters.y), 44.0);
    const float lowerBastionRise = evaluateFacetedTowerProfile(lowerBastionNorm, wallTransitionRatio, 3.0, strataPhase,
                                                               lowerWallBand, lowerBrowBand);

    const float2 crownLocal = warpedTowerLocal - crownStepShiftMeters;
    const float crownColumnNorm =
        evaluateFacetedRockColumnNorm(crownLocal, capAxesMeters * float2(0.76, 0.84), asymmetryPhase + 0.55) +
        fractureRibDelta * 0.72;
    float crownWallBand = 0.0;
    float crownBrowBand = 0.0;
    const float crownRise = evaluateFacetedTowerProfile(crownColumnNorm, wallTransitionRatio * 1.02, 2.0,
                                                        strataPhase + 0.8, crownWallBand, crownBrowBand);

    const float crownTiltMeters = clamp(localMeters.x * 0.056 - localMeters.y * 0.038, -26.0, 26.0);
    const float lowerBastionMeters = (mainCapHeightMeters * 0.84 + crownTiltMeters * 0.85) * lowerBastionRise;
    const float upperCrownMeters = (mainCapHeightMeters + crownTiltMeters) * crownRise;
    const float mainBastionMeters = evaluateSmoothMaximumZeroPreserving(lowerBastionMeters, upperCrownMeters, 24.0);

    // 3. Separated angular companion side spire rising cleanly from the shared asymmetric talus apron.
    const float2 sideSpireLocal = warpedTowerLocal - sideSpireOffsetMeters;
    const float2 rotatedSideSpire = float2(sideSpireLocal.x * 0.82 - sideSpireLocal.y * 0.57,
                                           sideSpireLocal.x * 0.57 + sideSpireLocal.y * 0.82);
    const float sideSpireColumnNorm =
        evaluateFacetedRockColumnNorm(rotatedSideSpire, sideSpireAxesMeters, asymmetryPhase + 2.25) +
        fractureRibDelta * 0.78;
    float sideSpireWallBand = 0.0;
    float sideSpireBrowBand = 0.0;
    const float sideSpireOuterRatio = 1.0 + 60.0 / max(min(sideSpireAxesMeters.x, sideSpireAxesMeters.y), 34.0);
    const float sideSpireRise = evaluateFacetedTowerProfile(sideSpireColumnNorm, sideSpireOuterRatio, 2.5,
                                                            strataPhase - 0.6, sideSpireWallBand, sideSpireBrowBand);
    const float sideSpireTowerMeters = (sideSpireHeightMeters + crownTiltMeters * 0.65) * sideSpireRise;

    const float rockCastleMeters = evaluateSmoothMaximumZeroPreserving(mainBastionMeters, sideSpireTowerMeters, 22.0);
    const float monolithMeters = evaluateSmoothMaximumZeroPreserving(rockCastleMeters, combinedTalusMeters, 42.0);

    const float aboveTalusGate = smoothstep(combinedTalusMeters - 24.0, combinedTalusMeters + 36.0, rockCastleMeters);
    wallBandOut = saturate(max(max(lowerWallBand, crownWallBand), sideSpireWallBand) * aboveTalusGate);
    browBandOut = saturate(max(max(lowerBrowBand, crownBrowBand), sideSpireBrowBand) * aboveTalusGate);
    return monolithMeters;
}

float evaluateWestParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    return domainHorizontalMeters.x * 0.0 + fractureArticulation * 0.0;
}

float evaluateEastParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    const float2 deltaMeters = domainHorizontalMeters - float2(3620.0, 820.0);
    if (dot(deltaMeters, deltaMeters) > 1520.0 * 1520.0) {
        return 0.0;
    }
    const float cosineAngle = cos(-0.56);
    const float sineAngle = sin(-0.56);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);
    const float2 warp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00050 + float2(2.7, -1.9), 2u, 43319u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00050 + float2(-3.2, 2.4), 2u, 43997u)) * 165.0;
    const float2 warped = localMeters + warp;
    const float innerNorm = evaluateBlockySuperellipseNorm(warped, float2(300.0, 185.0));
    const float outerNorm = evaluateBlockySuperellipseNorm(warped, float2(1040.0, 790.0));
    const float blend = saturate((innerNorm - 1.0) / max(innerNorm / max(outerNorm, 1.0e-4) - 1.0, 0.25));
    const float flatTopPlateau = 1.0 - smoothstep(0.0, 1.0, blend);
    return 0.445 * evaluateSafeLandformNonNegativePower(flatTopPlateau, 1.15) * lerp(0.95, 1.05, fractureArticulation);
}

float evaluateSlenderSpirePairMeters(float2 domainHorizontalMeters, float fractureArticulation,
                                     float parentBlockTiltMeters, out float spireCliffBandOut,
                                     out float spireBrowBandOut) {
    const float unusedGuard = fractureArticulation * 0.0;
    float bandSouthWest = 0.0;
    float browSouthWest = 0.0;
    const float southWestMonolithMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-1480.0, 3080.0), 0.36, float2(158.0, 88.0), float2(860.0, 740.0),
        float2(272.0, -52.0), float2(58.0, 44.0), float2(-34.0, 14.0), normalize(float2(0.76, 0.65)), 820.0, 625.0,
        0.78, 0.85, 41117u, bandSouthWest, browSouthWest);

    float bandSouthernSpire = 0.0;
    float browSouthernSpire = 0.0;
    const float southernSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(460.0, 2420.0), -0.44, float2(148.0, 84.0), float2(780.0, 680.0),
        float2(258.0, -76.0), float2(54.0, 42.0), float2(-30.0, -14.0), normalize(float2(0.56, 0.83)), 750.0, 545.0,
        0.76, 2.15, 42223u, bandSouthernSpire, browSouthernSpire);

    float bandFarWest = 0.0;
    float browFarWest = 0.0;
    const float farWestSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-3620.0, 1280.0), 0.72, float2(128.0, 72.0), float2(700.0, 610.0),
        float2(210.0, 64.0), float2(50.0, 38.0), float2(-26.0, -12.0), normalize(float2(0.68, 0.73)), 700.0, 515.0,
        0.75, 3.65, 44449u, bandFarWest, browFarWest);

    float combinedOutliers = evaluateSmoothMaximumZeroPreserving(southWestMonolithMeters, southernSpireMeters, 48.0);
    combinedOutliers = evaluateSmoothMaximumZeroPreserving(combinedOutliers, farWestSpireMeters, 46.0);
    const float tiltWeight = smoothstep(140.0, 460.0, combinedOutliers);
    spireCliffBandOut = saturate(max(bandSouthWest, max(bandSouthernSpire, bandFarWest)));
    spireBrowBandOut = saturate(max(browSouthWest, max(browSouthernSpire, browFarWest)));
    return max(combinedOutliers + parentBlockTiltMeters * 0.45 * tiltWeight + unusedGuard, 0.0);
}
