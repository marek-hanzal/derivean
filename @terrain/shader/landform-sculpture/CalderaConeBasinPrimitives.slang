// Pure physical-geometric summit collapse basin and resurgent inner cone primitives for Regime 3 (Caldera Cone
// Massif): five overlapping arcuate collapse scallops, rugged buttressed 44-52 deg terraced inner collapse headwalls
// with irregular stratified exposure ledges and coalescing scree/talus cones, broad rocky rim crest preventing shadow
// step-skipping (zero bathtub rim overshoot), and offset resurgent inner cone with radial rills, angular summit pit,
// and rough basal flow apron. Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"

float evaluateRotatedEllipseNorm(float2 offsetMeters, float2 semiAxesMeters, float rotationRadians) {
    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 alignedMeters = float2(offsetMeters.x * cosineAngle + offsetMeters.y * sineAngle,
                                        -offsetMeters.x * sineAngle + offsetMeters.y * cosineAngle);
    return length(alignedMeters / max(semiAxesMeters, float2(40.0, 40.0)));
}

// Five overlapping elliptical collapse arcs producing organic arcuate slump scallops and sharp inward headwall cusps
// (never a sterile geometric circle). Returns normalized radius (< 1.0 inside basin, == 1.0 on scalloped collapse wall).
float evaluateScallopedBasinRadius(float2 domainHorizontalMeters, float2 basinCenterMeters) {
    const float2 relativeMeters = domainHorizontalMeters - basinCenterMeters;
    const float2 slumpWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00090 + float2(2.4, -1.8), 2u, 51109u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00090 + float2(-3.1, 2.7), 2u, 52237u)) * 72.0;
    const float2 warpedMeters = relativeMeters + slumpWarpMeters;

    const float arcCore = evaluateRotatedEllipseNorm(warpedMeters - float2(-80.0, -40.0), float2(775.0, 705.0), 0.24);
    const float arcNorthWest =
        evaluateRotatedEllipseNorm(warpedMeters - float2(-155.0, -305.0), float2(590.0, 520.0), -0.36);
    const float arcNorthEast =
        evaluateRotatedEllipseNorm(warpedMeters - float2(265.0, -215.0), float2(580.0, 510.0), 0.48);
    const float arcSouthWest =
        evaluateRotatedEllipseNorm(warpedMeters - float2(-195.0, 265.0), float2(570.0, 500.0), -0.50);
    const float arcSouthEast =
        evaluateRotatedEllipseNorm(warpedMeters - float2(280.0, 235.0), float2(600.0, 520.0), 0.62);

    float combinedRadius = evaluateSmoothMinimum(arcCore, arcNorthWest, 0.075);
    combinedRadius = evaluateSmoothMinimum(combinedRadius, arcNorthEast, 0.075);
    combinedRadius = evaluateSmoothMinimum(combinedRadius, arcSouthWest, 0.075);
    combinedRadius = evaluateSmoothMinimum(combinedRadius, arcSouthEast, 0.075);
    return max(combinedRadius, 0.0);
}

// Rugged craggy terraced inner collapse headwalls (44-52 deg) with vertical fractured rock buttresses, recessed scree
// chutes, irregular monotonic stratified exposure ledges, coalescing fan-shaped inner talus cones along the wall toe,
// and gently dished basin floor. Intersects the outer cone via strict smooth minimum (solid rocky rim width -> zero
// bathtub rim overshoot and silky shadow casting across the caldera floor!).
float evaluateCollapsedSummitBasinMeters(float2 domainHorizontalMeters, float2 basinCenterMeters,
                                         float outerEdificeReliefMeters, out float basinRadiusOut,
                                         out float innerHeadwallMaskOut, out float rimProtectionMaskOut) {
    const float basinRadius = evaluateScallopedBasinRadius(domainHorizontalMeters, basinCenterMeters);
    basinRadiusOut = basinRadius;

    const float2 radialVectorMeters = domainHorizontalMeters - basinCenterMeters;
    const float radialLengthMeters = max(length(radialVectorMeters), 1.0);
    const float2 radialUnit = radialVectorMeters / radialLengthMeters;

    const float floorUndulation =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0015 + float2(-1.9, 3.2), 3u, 53407u);
    const float basinFloorReliefMeters =
        916.0 + 34.0 * smoothstep(0.0, 0.58, basinRadius) +
        14.0 * floorUndulation * (1.0 - smoothstep(0.40, 0.68, basinRadius));

    // World-space rocky headwall buttresses & recessed scree chutes (zero polar seam or smooth ceramic look!).
    const float2 headwallSampleMeters = domainHorizontalMeters - radialUnit * (radialLengthMeters * 0.44);
    const float primaryButtressNoise =
        evaluateSimplexNoiseWithGradient2D(headwallSampleMeters * 0.0048 + float2(3.7, -2.1), 54121u).x;
    const float secondaryCragNoise =
        evaluateSimplexNoiseWithGradient2D(headwallSampleMeters * 0.0096 + float2(-2.5, 4.1), 54917u).x;
    const float fineFractureRib =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0150 + float2(1.9, -3.3), 55213u).x;
    const float headwallChuteFactor = saturate(0.5 - 0.5 * (primaryButtressNoise * 0.68 + secondaryCragNoise * 0.32));
    const float buttressRadiusShift =
        (primaryButtressNoise * 0.056 + secondaryCragNoise * 0.025 + fineFractureRib * 0.010) *
        smoothstep(0.40, 0.64, basinRadius);

    const float articulatedBasinRadius = max(basinRadius + buttressRadiusShift, 0.0);
    const float wallProgress = saturate((articulatedBasinRadius - 0.44) / 0.72);

    // Irregular stratified rock ledges modulated smoothly in world space so they read as dipping rock bands, not rings.
    const float strataTiltOffset =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0012 + float2(-4.1, 2.3), 55411u).x * 0.068;
    const float shiftedProgress = saturate(wallProgress + strataTiltOffset);
    const float ledgeBandA = smoothstep(0.20, 0.29, shiftedProgress) * 32.0;
    const float ledgeBandB = smoothstep(0.48, 0.57, shiftedProgress) * 34.0;
    const float ledgeBandC = smoothstep(0.73, 0.82, shiftedProgress) * 28.0;
    const float intactLedgeWeight = lerp(0.32, 1.0, 1.0 - headwallChuteFactor);

    // Terraced 44-52 deg inner wall (slope ~ 760 / 610 = 1.24 = 51 deg average, stepped by resistant rock ledges)
    // paired with a 46 m smooth-minimum rim chamfer gives a sturdy craggy rock rim with silky continuous shadows!
    const float steepHeadwallReliefMeters =
        basinFloorReliefMeters + max(articulatedBasinRadius - 0.44, 0.0) * 765.0 +
        (ledgeBandA + ledgeBandB + ledgeBandC) * intactLedgeWeight * smoothstep(0.45, 0.60, articulatedBasinRadius) +
        (secondaryCragNoise * 18.0 + fineFractureRib * 8.0) * smoothstep(0.08, 0.28, wallProgress);

    // Coalescing fan-shaped inner scree/talus cones spilling farther out onto the floor beneath recessed rock chutes.
    const float talusFanSupply = lerp(0.66, 1.42, smoothstep(0.24, 0.82, headwallChuteFactor));
    const float talusMicroTexture =
        evaluateSimplexFractalNoise2D(headwallSampleMeters * 0.0068 + float2(4.2, -3.5), 2u, 55609u) * 10.0;
    const float talusRadialStart = lerp(0.44, 0.28, smoothstep(0.28, 0.80, headwallChuteFactor));
    const float talusRise = evaluateSafeLandformNonNegativePower(smoothstep(talusRadialStart, 0.84, basinRadius), 1.92);
    const float innerScreeReliefMeters =
        basinFloorReliefMeters + (205.0 * talusFanSupply + talusMicroTexture) * talusRise;

    const float wallWithFloorMeters = evaluateSmoothMaximum(basinFloorReliefMeters, steepHeadwallReliefMeters, 32.0);
    const float interiorBasinSurfaceMeters = evaluateSmoothMaximum(wallWithFloorMeters, innerScreeReliefMeters, 38.0);

    // Strictly monotonic downward chamfer intersection: solid craggy rim crest, zero bathtub lip, zero shadow teeth!
    const float collapsedReliefMeters =
        evaluateSmoothMinimum(outerEdificeReliefMeters, interiorBasinSurfaceMeters, 46.0);

    const float surfaceDifferenceMeters = interiorBasinSurfaceMeters - outerEdificeReliefMeters;
    const float normalizedRimOffset = surfaceDifferenceMeters / 92.0;
    const float rimCollarProximity = exp(-(normalizedRimOffset * normalizedRimOffset));
    const float insideBasinGate = 1.0 - smoothstep(-15.0, 110.0, surfaceDifferenceMeters);
    const float fullInteriorShield = 1.0 - smoothstep(0.98, 1.12, basinRadius);

    innerHeadwallMaskOut = saturate(smoothstep(0.50, 0.72, articulatedBasinRadius) * insideBasinGate);
    rimProtectionMaskOut = saturate(max(rimCollarProximity * 0.96, fullInteriorShield * 0.96));
    return collapsedReliefMeters;
}

// Secondary resurgent inner cone offset inside the caldera floor (Wizard Island style): crisp radial flank rills,
// angular notched summit crater rim, recessed central vent pit, and rough blocky basal apron lapping onto the floor.
float evaluateResurgentInnerConeMeters(float2 domainHorizontalMeters, float2 coneCenterMeters,
                                       out float resurgentProtectionOut) {
    const float2 deltaMeters = domainHorizontalMeters - coneCenterMeters;
    if (dot(deltaMeters, deltaMeters) > 640.0 * 640.0) {
        resurgentProtectionOut = 0.0;
        return 0.0;
    }
    const float deltaLengthMeters = max(length(deltaMeters), 1.0);
    const float2 radialUnit = deltaMeters / deltaLengthMeters;
    const float2 warpMeters = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0038 + float2(1.4, -2.9), 56113u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0038 + float2(-2.8, 1.7), 56891u).x) * 28.0;
    const float coneNorm = evaluateRotatedEllipseNorm(deltaMeters + warpMeters, float2(420.0, 375.0), -0.44);
    const float radialRemainder = saturate(1.0 - coneNorm);

    // Non-periodic world-space radial flank rills & rocky spatter ribs (eliminates smooth Hershey's-kiss cone look!).
    const float2 rillSampleMeters = domainHorizontalMeters - radialUnit * (deltaLengthMeters * 0.45);
    const float flankRillSignal =
        evaluateSimplexNoiseWithGradient2D(rillSampleMeters * 0.0115 + float2(3.1, 2.2), 57413u).x * 0.65 +
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0190 + float2(-2.4, 3.8), 57557u).x * 0.35;
    const float rimCragSignal =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0095 + float2(4.2, -1.7), 57649u).x;
    const float rawConeMeters =
        (315.0 + 24.0 * rimCragSignal * smoothstep(0.45, 0.85, radialRemainder)) *
            evaluateSafeLandformNonNegativePower(radialRemainder, 1.46) *
            (1.0 + 0.11 * flankRillSignal * smoothstep(0.10, 0.65, radialRemainder));

    // Rough blocky basal flow apron extending off the east-southeast toe of the resurgent cone onto the caldera floor.
    const float apronNorm =
        evaluateRotatedEllipseNorm(deltaMeters - float2(205.0, 62.0) + warpMeters * 1.15, float2(270.0, 195.0), 0.28);
    const float apronBlockyNoise =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0095 + float2(-1.3, 4.4), 3u, 57731u);
    const float basalApronMeters = (48.0 + 16.0 * apronBlockyNoise) * (1.0 - smoothstep(0.58, 1.0, apronNorm));

    const float pitRadiusMeters = length((deltaMeters + warpMeters * 0.45) / float2(118.0, 104.0));
    const float pitFunnelMeters = 168.0 + max(pitRadiusMeters - 0.14, 0.0) * 165.0;
    const float pittedConeMeters = evaluateSmoothMinimum(rawConeMeters, pitFunnelMeters, 13.0);
    const float combinedResurgentMeters =
        evaluateSmoothMaximumZeroPreserving(max(pittedConeMeters, 0.0), max(basalApronMeters, 0.0), 14.0);

    resurgentProtectionOut =
        saturate(max(smoothstep(0.10, 0.68, radialRemainder), 1.0 - smoothstep(0.62, 1.02, apronNorm)) * 0.96);
    return combinedResurgentMeters;
}
