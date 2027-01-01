// Standalone erosional remnant monolith towers for Regime 2: broad, silky-smooth sweeping 30-35 deg conical-concave
// talus pedestals spanning the lower 46-56% of total tower height (2.5x-3.2x upper tower width, feathering invisibly
// into the flat 48 m plain with ZERO umbrella pleats, ZERO saucer step, ZERO collar ring), crowned by crisp, angular,
// multi-faceted, stepped, vertically fractured rock bastions with asymmetric separated companion side spires.
// Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/SteppedBlockStrataPrimitives.slang"

// Crisp asymmetric six-plane angular cleavage-column norm breaking cylindrical/rounded-rectangle symmetry into flat
// multi-faceted rock faces and sharp oblique fracture corners (tight 0.08 bevel keeps corners angular yet smooth).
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
        evaluateSmoothMaximum(planeEast, planeWest, 0.085),
        evaluateSmoothMaximum(planeSouth, planeNorth, 0.085), 0.085);
    const float obliqueMax = evaluateSmoothMaximum(planeObliqueFirst, planeObliqueSecond, 0.095);
    return max(evaluateSmoothMaximum(cardinalMax, obliqueMax, 0.085), 0.0);
}

// Strictly monotonic chamfered angular rock column rise: bold ~72-76 deg sheer faceted cliff walls rising decisively
// out of the 32 deg scree pedestal and transitioning via a clean weathered chamfer into an angular flat-tilted crown.
float evaluateFacetedTowerProfile(float columnNorm, float outerTransitionRatio, out float wallBandOut,
                                  out float browBandOut) {
    const float safeOuter = max(outerTransitionRatio, 1.32);
    const float normalizedDistance = saturate((columnNorm - 1.0) / (safeOuter - 1.0));
    const float rawProgress = 1.0 - normalizedDistance;
    const float chamferedProgress = rawProgress / (rawProgress + (1.0 - rawProgress) * 0.72);
    const float rise = smoothstep(0.0, 1.0, chamferedProgress);
    wallBandOut = saturate(smoothstep(0.18, 0.44, rise) * (1.0 - smoothstep(0.76, 0.94, rise)) * 1.35);
    browBandOut = saturate(smoothstep(0.14, 0.40, rise) * (1.0 - smoothstep(0.96, 1.0, rise)) +
                           smoothstep(0.64, 0.92, columnNorm) * (1.0 - smoothstep(1.06, 1.30, columnNorm)));
    return rise;
}

// Evaluates a stepped multi-faceted remnant monolith tower (asymmetric two-level stepped angular rock bastion + ONE
// distinctly separated offset angular side spire) rising boldly out of a broad, smooth, sweeping 46-56% conical-concave
// 30-35 deg talus pedestal (zero umbrella pleats, zero saucer collar, zero smooth rounded plug).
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
        max(pedestalAxesMeters.x, pedestalAxesMeters.y) * 1.28 + length(sideSpireOffsetMeters) + 260.0;
    if (dot(deltaMeters, deltaMeters) > maximumBoundMeters * maximumBoundMeters) {
        return 0.0;
    }

    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);

    // Bold vertical joint pilasters & recessed conjugate fracture clefts ONLY on the upper rock walls (breaks smooth
    // plug surfaces into articulated craggy sandstone bastions without ever wrinkling the sweeping talus cone!).
    const float2 jointAxisA = float2(localMeters.x * 0.84 + localMeters.y * 0.54,
                                     -localMeters.x * 0.54 + localMeters.y * 0.84);
    const float2 jointAxisB = float2(localMeters.x * 0.34 - localMeters.y * 0.94,
                                     localMeters.x * 0.94 + localMeters.y * 0.34);
    const float jointRibSignal =
        evaluateSimplexNoiseWithGradient2D(jointAxisA * float2(0.0052, 0.0024) + float2(1.7, -2.4), seedSalt ^ 0x3197u)
                .x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(jointAxisB * float2(0.0046, 0.0021) + float2(-2.9, 1.8), seedSalt ^ 0x62B3u)
                .x *
            0.45;
    const float jointFissureA = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(jointAxisA * float2(0.0062, 0.0025) + float2(-1.3, 3.1), seedSalt ^ 0x94D1u)
            .x,
        0.16);
    const float jointFissureB = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(jointAxisB * float2(0.0056, 0.0023) + float2(2.6, -1.9), seedSalt ^ 0xC419u)
            .x,
        0.16);
    const float fractureRibDelta =
        jointRibSignal * 0.145 + pow(saturate(max(jointFissureA, jointFissureB * 0.90)), 2.0) * 0.20;

    const float2 gentleTowerWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0017 + float2(2.3, -1.7), seedSalt).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0017 + float2(-3.1, 2.5), seedSalt ^ 0x4B2Du).x) *
        (min(capAxesMeters.x, capAxesMeters.y) * 0.20);
    const float2 warpedTowerLocal = localMeters + gentleTowerWarp;

    // 1. Silky-smooth, broad sweeping conical-concave 30-35 deg talus pedestal (48-56% height at the cliff foot,
    //    2.6x-3.2x tower width, zero radial umbrella pleats, C2-flat invisible feathering into the 48 m plain!).
    const float2 pedestalCenterLocal = sideSpireOffsetMeters * 0.30;
    const float2 pedestalDelta = localMeters - pedestalCenterLocal;
    const float2 smoothPedestalWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00046 + float2(1.9, -2.4), seedSalt ^ 0x5E19u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00046 + float2(-2.6, 3.1), seedSalt ^ 0x7C23u).x) *
        (min(pedestalAxesMeters.x, pedestalAxesMeters.y) * 0.085);
    const float2 warpedPedestalLocal = pedestalDelta + smoothPedestalWarp;

    // Gentle organic 2D Simplex debris-fan lobes (strictly spatial, ZERO periodic angular/umbrella flutes!).
    const float directionalBias = dot(normalize(pedestalDelta + float2(1.0e-4, 0.0)), spillDirectionUnit);
    const float organicLobeShift =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00088 + float2(2.4, -3.1), 2u, seedSalt ^ 0xA92Fu);
    const float pedestalStretch = 1.0 + 0.11 * directionalBias + 0.055 * organicLobeShift;
    const float2 stretchedPedestalAxes = pedestalAxesMeters * pedestalStretch;
    const float pedestalNorm = length(warpedPedestalLocal / max(stretchedPedestalAxes, float2(140.0, 140.0)));
    const float pedestalRadial = saturate(1.0 - pedestalNorm);
    const float subtleSpatialUndulation =
        1.0 + 0.042 * evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00095 + float2(-1.4, 2.7), 2u,
                                                    seedSalt ^ 0xB351u) *
                  smoothstep(0.10, 0.55, pedestalRadial);
    const float mainTalusPedestalMeters =
        mainCapHeightMeters * clamp(talusApexRatio + 0.035 * directionalBias, 0.74, 0.88) *
        pow(pedestalRadial, 2.12) * subtleSpatialUndulation;

    // 2. Angular, stepped, multi-faceted main rock bastion: broader lower-upper rock slab stepped cleanly into a
    //    craggy offset upper caprock crown (authentic stratified weathered rock castle — zero smooth plug look!).
    const float lowerBastionNorm =
        evaluateFacetedRockColumnNorm(warpedTowerLocal, capAxesMeters * float2(1.10, 1.06), asymmetryPhase) +
        fractureRibDelta;
    float lowerWallBand = 0.0;
    float lowerBrowBand = 0.0;
    const float wallTransitionRatio = 1.0 + 88.0 / max(min(capAxesMeters.x, capAxesMeters.y), 44.0);
    const float lowerBastionRise =
        evaluateFacetedTowerProfile(lowerBastionNorm, wallTransitionRatio, lowerWallBand, lowerBrowBand);

    const float2 crownLocal = warpedTowerLocal - crownStepShiftMeters;
    const float crownColumnNorm =
        evaluateFacetedRockColumnNorm(crownLocal, capAxesMeters * float2(0.76, 0.86), asymmetryPhase + 0.55) +
        fractureRibDelta * 0.90;
    float crownWallBand = 0.0;
    float crownBrowBand = 0.0;
    const float crownRise =
        evaluateFacetedTowerProfile(crownColumnNorm, wallTransitionRatio * 1.05, crownWallBand, crownBrowBand);

    const float crownTiltMeters = clamp(localMeters.x * 0.056 - localMeters.y * 0.038, -26.0, 26.0);
    const float lowerBastionMeters = (mainCapHeightMeters * 0.86 + crownTiltMeters * 0.85) * lowerBastionRise;
    const float upperCrownMeters = (mainCapHeightMeters + crownTiltMeters) * crownRise;
    const float mainBastionMeters = evaluateSmoothMaximumZeroPreserving(lowerBastionMeters, upperCrownMeters, 30.0);

    // 3. ONE distinctly separated angular side spire rising from the SAME sweeping conical talus pedestal (classic
    //    asymmetric twin-spire rock silhouette with a crisp V-notch saddle down to the high scree cone!).
    const float2 sideSpireLocal = warpedTowerLocal - sideSpireOffsetMeters;
    const float2 rotatedSideSpire = float2(sideSpireLocal.x * 0.82 - sideSpireLocal.y * 0.57,
                                           sideSpireLocal.x * 0.57 + sideSpireLocal.y * 0.82);
    const float sideSpireColumnNorm =
        evaluateFacetedRockColumnNorm(rotatedSideSpire, sideSpireAxesMeters, asymmetryPhase + 2.25) +
        fractureRibDelta * 0.85;
    float sideSpireWallBand = 0.0;
    float sideSpireBrowBand = 0.0;
    const float sideSpireOuterRatio = 1.0 + 68.0 / max(min(sideSpireAxesMeters.x, sideSpireAxesMeters.y), 34.0);
    const float sideSpireRise = evaluateFacetedTowerProfile(
        sideSpireColumnNorm, sideSpireOuterRatio, sideSpireWallBand, sideSpireBrowBand);
    const float sideSpireTowerMeters = (sideSpireHeightMeters + crownTiltMeters * 0.65) * sideSpireRise;

    const float2 sidePedestalDelta = warpedPedestalLocal - (sideSpireOffsetMeters - pedestalCenterLocal);
    const float sidePedestalNorm = length(sidePedestalDelta / max(stretchedPedestalAxes * 0.72, float2(110.0, 110.0)));
    const float sideTalusMeters = sideSpireHeightMeters * 0.80 * pow(saturate(1.0 - sidePedestalNorm), 2.12);

    const float combinedTalusMeters = evaluateSmoothMaximumZeroPreserving(mainTalusPedestalMeters, sideTalusMeters, 72.0);
    const float rockCastleMeters = evaluateSmoothMaximumZeroPreserving(mainBastionMeters, sideSpireTowerMeters, 20.0);
    const float monolithMeters = evaluateSmoothMaximumZeroPreserving(rockCastleMeters, combinedTalusMeters, 36.0);

    const float aboveTalusGate = smoothstep(combinedTalusMeters - 24.0, combinedTalusMeters + 36.0, rockCastleMeters);
    wallBandOut = saturate(max(max(lowerWallBand, crownWallBand), sideSpireWallBand) * aboveTalusGate);
    browBandOut = saturate(max(max(lowerBrowBand, crownBrowBand), sideSpireBrowBand) * aboveTalusGate);
    return monolithMeters;
}

float evaluateWestParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    return domainHorizontalMeters.x * 0.0 + fractureArticulation * 0.0;
}

// Crisp flat-topped southeastern angular stepped outlier bench landing cleanly on East Tier 2 (zero knobby dome!).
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
    return 0.445 * pow(flatTopPlateau, 1.15) * lerp(0.95, 1.05, fractureArticulation);
}

// Evaluates all 3 standalone stepped rock monoliths with broad smooth 48-56% conical talus pedestals and craggy
// multi-faceted asymmetric fractured rock crowns across the open southern and western plains.
float evaluateSlenderSpirePairMeters(float2 domainHorizontalMeters, float fractureArticulation,
                                     float parentBlockTiltMeters, out float spireCliffBandOut,
                                     out float spireBrowBandOut) {
    const float unusedGuard = fractureArticulation * 0.0;
    float bandSouthWest = 0.0;
    float browSouthWest = 0.0;
    // Outlier 1 (Southwest asymmetric twin-spire monolith): pushed forward in the open plain, breaking diagonal line.
    const float southWestMonolithMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-1480.0, 3080.0), 0.36, float2(158.0, 88.0), float2(960.0, 840.0),
        float2(272.0, -52.0), float2(58.0, 44.0), float2(-42.0, 16.0), normalize(float2(0.72, 0.69)), 820.0, 625.0,
        0.82, 0.85, 41117u, bandSouthWest, browSouthWest);

    float bandSouthernSpire = 0.0;
    float browSouthernSpire = 0.0;
    // Outlier 2 (Central-south twin-stepped angular monolith): staggered north-east near corridor mouth (non-linear!).
    const float southernSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(460.0, 2420.0), -0.44, float2(148.0, 84.0), float2(880.0, 770.0),
        float2(258.0, -76.0), float2(54.0, 42.0), float2(-38.0, -18.0), normalize(float2(-0.58, 0.81)), 750.0, 545.0,
        0.80, 2.15, 42223u, bandSouthernSpire, browSouthernSpire);

    float bandFarWest = 0.0;
    float browFarWest = 0.0;
    // Outlier 3 (Far-west fractured fin & companion spire): flanking the western canyon mouth on an asymmetric arc.
    const float farWestSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-3620.0, 1280.0), 0.72, float2(128.0, 72.0), float2(780.0, 680.0),
        float2(210.0, 64.0), float2(50.0, 38.0), float2(-32.0, -14.0), normalize(float2(-0.74, 0.67)), 700.0, 515.0,
        0.79, 3.65, 44449u, bandFarWest, browFarWest);

    float combinedOutliers = evaluateSmoothMaximumZeroPreserving(southWestMonolithMeters, southernSpireMeters, 48.0);
    combinedOutliers = evaluateSmoothMaximumZeroPreserving(combinedOutliers, farWestSpireMeters, 46.0);
    const float tiltWeight = smoothstep(140.0, 460.0, combinedOutliers);
    spireCliffBandOut = saturate(max(bandSouthWest, max(bandSouthernSpire, bandFarWest)));
    spireBrowBandOut = saturate(max(browSouthWest, max(browSouthernSpire, browFarWest)));
    return max(combinedOutliers + parentBlockTiltMeters * 0.45 * tiltWeight + unusedGuard, 0.0);
}
