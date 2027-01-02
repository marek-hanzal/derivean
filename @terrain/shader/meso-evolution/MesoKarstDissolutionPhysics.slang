// Physical-geometric helpers for Operator 9 (KarstDissolutionPass):
// Preserves the 5 monumental varied-scale collapse sinkholes (tiankeng / funnel uvalas) & winding dry blind inlet
// valleys on the elevated western limestone plateau, while preserving the crisp standalone Guilin fenglin sugarloaf
// towers rising out of the silky-flat alluviated valley floor (Ford & Williams 2007 Ch. 9-10; Waltham 2008).
// ZERO fused snot-mass cockpit webs, ZERO vertical organ-pipe grid aliasing! Strictly <= 250 lines, zero abbreviations.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"
#include "meso-evolution/MesoPlanetaryWorldLockedHelpers.slang"

// Evaluates one organic irregular terraced collapse amphitheater + its sinuous incised blind dry inlet valley
// draining uphill bedrock directly into the swallow-hole mouth (ZERO uniform golf-ball dimples!).
float evaluateCollapseBasinWithBlindValleyMeters(float2 domainHorizontalMeters, float2 basinCenterMeters,
                                                 float2 basinRadiiMeters, float rotationRadians,
                                                 float basinDepthMeters, float2 valleySourceMeters,
                                                 float valleyWidthMeters, float valleyDepthMeters, uint seedSalt) {
    const float2 relativeMeters = domainHorizontalMeters - basinCenterMeters;
    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 rotatedMeters =
        float2(relativeMeters.x * cosineAngle + relativeMeters.y * sineAngle,
               -relativeMeters.x * sineAngle + relativeMeters.y * cosineAngle);
    const float rimWarp =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0022 + basinCenterMeters * 0.0007, 3u,
                                      seedSalt ^ 0x714Du) *
        0.26;
    const float normalizedRadius = length(rotatedMeters / max(basinRadiiMeters, float2(48.0, 48.0))) + rimWarp;

    float collapseDepthMeters = 0.0;
    if (normalizedRadius < 1.15) {
        const float outerCliffWall = 1.0 - smoothstep(0.66, 1.08, normalizedRadius);
        const float innerStratifiedTier = 1.0 - smoothstep(0.32, 0.66, normalizedRadius);
        const float rubbleFloorNoise =
            evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0045 + float2(2.1, -1.7), 2u, seedSalt ^ 0x3D9Bu) *
            0.08;
        const float tieredProfile =
            saturate(outerCliffWall * 0.64 + innerStratifiedTier * 0.44 + rubbleFloorNoise * outerCliffWall);
        collapseDepthMeters = tieredProfile * basinDepthMeters;
    }

    const float2 valleyVector = basinCenterMeters - valleySourceMeters;
    const float valleyLength = max(length(valleyVector), 120.0);
    const float2 valleyTangent = valleyVector / valleyLength;
    const float2 valleyNormal = float2(-valleyTangent.y, valleyTangent.x);
    const float2 fromSource = domainHorizontalMeters - valleySourceMeters;
    const float alongFraction = dot(fromSource, valleyTangent) / valleyLength;

    float blindValleyDepthMeters = 0.0;
    if (alongFraction > -0.14 && alongFraction < 1.08) {
        const float meanderMeters =
            evaluateSimplexFractalNoise2D(float2(alongFraction * 1.45 + basinCenterMeters.x * 0.001, 1.7), 2u,
                                          seedSalt ^ 0x9B31u) *
            (valleyWidthMeters * 1.05);
        const float lateralDistance = abs(dot(fromSource, valleyNormal) - meanderMeters);
        const float localHalfWidth = valleyWidthMeters * lerp(0.62, 1.38, saturate(alongFraction));
        const float crossSection =
            evaluateSafeMesoNonNegativePower(1.0 - smoothstep(localHalfWidth * 0.16, localHalfWidth * 1.40,
                                                              lateralDistance),
                                             1.25);
        const float headwaterFade =
            smoothstep(-0.10, 0.20, alongFraction) * (1.0 - smoothstep(0.92, 1.08, alongFraction));
        const float longitudinalDeepening = lerp(0.42, 1.0, saturate(alongFraction));
        blindValleyDepthMeters = crossSection * headwaterFade * longitudinalDeepening * valleyDepthMeters;
    }
    return max(collapseDepthMeters, blindValleyDepthMeters);
}

// 5 dramatic varied-scale geologically connected collapse monuments on the elevated western limestone plateau
// (1 giant compound tiankeng + 4 irregular funnel uvalas fed by winding dry blind valleys — PRESERVED!).
float evaluateMonumentalPlateauCollapseDolinesMeters(float2 domainHorizontalMeters, float fractureSpacingMeters,
                                                     float maximumDepthMeters, float azimuthRadians, uint seedSalt) {
    if (maximumDepthMeters <= 0.1) {
        return 0.0;
    }
    const float scaleFactor = clamp(fractureSpacingMeters / 920.0, 0.72, 1.35);
    const float tiankengPrimary = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-2680.0, -320.0), float2(510.0, 375.0) * scaleFactor, azimuthRadians + 0.28,
        maximumDepthMeters * 1.46, float2(-4460.0, -1320.0), 210.0 * scaleFactor, maximumDepthMeters * 0.86,
        seedSalt ^ 0x1A2Bu);
    const float tiankengSecondaryLobe = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-2240.0, -640.0), float2(315.0, 255.0) * scaleFactor, azimuthRadians - 0.65,
        maximumDepthMeters * 1.16, float2(-2960.0, -1840.0), 160.0 * scaleFactor, maximumDepthMeters * 0.62,
        seedSalt ^ 0x2B3Cu);
    const float southCompoundUvala = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-2280.0, 1740.0), float2(405.0, 270.0) * scaleFactor, azimuthRadians + 0.54,
        maximumDepthMeters * 1.24, float2(-4180.0, 2640.0), 190.0 * scaleFactor, maximumDepthMeters * 0.74,
        seedSalt ^ 0x4C5Du);
    const float northCollapseSink = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-3060.0, -2420.0), float2(310.0, 235.0) * scaleFactor, azimuthRadians - 0.42,
        maximumDepthMeters * 1.12, float2(-4460.0, -3340.0), 160.0 * scaleFactor, maximumDepthMeters * 0.64,
        seedSalt ^ 0x6E7Fu);
    const float westFunnelDoline = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-3620.0, 760.0), float2(260.0, 200.0) * scaleFactor, azimuthRadians + 1.12,
        maximumDepthMeters * 1.02, float2(-4680.0, 160.0), 140.0 * scaleFactor, maximumDepthMeters * 0.56,
        seedSalt ^ 0x8A91u);
    const float southNotchDoline = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-2820.0, 3160.0), float2(275.0, 205.0) * scaleFactor, azimuthRadians - 0.95,
        maximumDepthMeters * 0.96, float2(-4300.0, 3780.0), 140.0 * scaleFactor, maximumDepthMeters * 0.52,
        seedSalt ^ 0xA3C5u);

    return max(max(max(tiankengPrimary, tiankengSecondaryLobe), max(southCompoundUvala, northCollapseSink)),
               max(westFunnelDoline, southNotchDoline));
}

void evaluateKarstDissolutionStep(float2 domainHorizontalMeters, float centerElevationMeters, float4 centerMaterial,
                                  float4 centerExtended, float2 gradientEastSouth, float localSlopeMagnitude,
                                  float averageNeighborElevation, float effectiveOperatorWeight, float edgeBorderFade,
                                  bool isFineLevel, MesoExtendedOperatorUniforms uniforms,
                                  out float nextElevationMetersOut, out float4 nextMaterialOut,
                                  out float4 nextExtendedOut) {
    const float operatorWeight = effectiveOperatorWeight;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;
    const float solubleHardnessThreshold = uniforms.karstHardnessAndFractures.x;
    const float fractureSpacingMeters = uniforms.karstHardnessAndFractures.y;
    const float fractureAzimuthRadians = uniforms.karstHardnessAndFractures.z;
    const float dissolutionRate = uniforms.karstHardnessAndFractures.w;
    const float dolineCollapseDepthMeters = uniforms.karstDolineTowerAndPolje.x;
    const float poljeBaseElevationMeters = uniforms.karstDolineTowerAndPolje.z;
    const float standingWaterDatumMeters = uniforms.karstDolineTowerAndPolje.w;
    const float resolutionScale = isFineLevel ? 0.22 : 1.0;

    const float heightAbovePoljeMeters = max(centerElevationMeters - poljeBaseElevationMeters, 0.0);
    const float abovePoljeGate = smoothstep(4.0, 24.0, heightAbovePoljeMeters);
    const float carbonateSolubility =
        smoothstep(solubleHardnessThreshold - 0.26, solubleHardnessThreshold + 0.08, centerMaterial.x);

    // Continuously transition between elevated soluble collapse-doline plateaus (plateauBenchZone -> 1) and standalone
    // clustered soluble towers with bedding fluting + basal polje planation (plateauBenchZone -> 0) — zero planetary clamp!
    const bool isPlanetarySeed = (uniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    const float planetaryProvinceWave =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00028 + float2(-1.9, 2.7), 2u, seedSalt ^ 0x5B29u) *
            0.5 +
        0.5;
    const float planetaryPlateauBenchZone = smoothstep(
        0.34, 0.72, planetaryProvinceWave * 0.72 + smoothstep(0.58, 0.84, centerMaterial.x) * 0.28);
    const float plateauBenchZone =
        isPlanetarySeed ? planetaryPlateauBenchZone : smoothstep(0.80, 0.87, centerMaterial.x);
    const float elevatedRockGate = smoothstep(32.0, 96.0, heightAbovePoljeMeters);
    const float monumentalDolines =
        isPlanetarySeed
            ? evaluateWorldLockedPlanetaryKarstDolineMeters(domainHorizontalMeters, fractureSpacingMeters,
                                                            dolineCollapseDepthMeters, fractureAzimuthRadians,
                                                            seedSalt ^ 0x1A2Bu)
            : evaluateMonumentalPlateauCollapseDolinesMeters(domainHorizontalMeters, fractureSpacingMeters,
                                                             dolineCollapseDepthMeters, fractureAzimuthRadians,
                                                             seedSalt ^ 0x1A2Bu);
    const float targetDolineDepth = monumentalDolines * elevatedRockGate * plateauBenchZone;
    const float dolineCarveStep = max(targetDolineDepth - centerExtended.z * 0.34, 0.0) * 0.34;

    // Gentle low-frequency stratified limestone bedding articulation on moderate tower slopes (strictly band-limited
    // so tower silhouettes stay crisp 52..65 deg with ZERO organ-pipe grid striping!).
    float beddingSolutionCarve = 0.0;
    if (!isFineLevel && plateauBenchZone < 0.5 && heightAbovePoljeMeters > 18.0) {
        const float moderateSlopeBand =
            smoothstep(0.45, 1.05, localSlopeMagnitude) * (1.0 - smoothstep(1.55, 2.25, localSlopeMagnitude));
        const float beddingWave =
            evaluateSimplexNoiseWithGradient2D(float2(centerElevationMeters * 0.022,
                                                      (domainHorizontalMeters.x + domainHorizontalMeters.y) * 0.0005),
                                               seedSalt ^ 0x7E41u)
                    .x *
                0.5 +
            0.5;
        beddingSolutionCarve = smoothstep(0.55, 0.92, beddingWave) * moderateSlopeBand * dissolutionRate * 0.14;
    }

    const float totalCarveMeters =
        min((dolineCarveStep + beddingSolutionCarve) * carbonateSolubility * abovePoljeGate * operatorWeight *
                resolutionScale * edgeBorderFade,
            max(heightAbovePoljeMeters, 0.0));

    // Silky-smooth alluviated polje floodplain planation strictly on dry corridors (never alters active watercourse!).
    const float dryPoljeFloorMask =
        (1.0 - smoothstep(1.5, 10.5, heightAbovePoljeMeters)) *
        smoothstep(standingWaterDatumMeters + 2.8, standingWaterDatumMeters + 5.8, centerElevationMeters);
    const float poljeFlattenDelta =
        (lerp(averageNeighborElevation, poljeBaseElevationMeters + 5.0, 0.18) - centerElevationMeters) *
        dryPoljeFloorMask * 0.16 * operatorWeight * resolutionScale * edgeBorderFade;

    nextElevationMetersOut = max(centerElevationMeters - totalCarveMeters + poljeFlattenDelta, 24.0);
    const float insolubleResidueDelta = totalCarveMeters * 0.10 * dryPoljeFloorMask;
    nextMaterialOut = float4(centerMaterial.x, centerMaterial.y,
                             min(centerMaterial.z + insolubleResidueDelta, 64.0), centerMaterial.w);
    const float towerDissolutionSignal =
        (1.0 - plateauBenchZone) * smoothstep(20.0, 140.0, heightAbovePoljeMeters) * 1.4;
    nextExtendedOut = float4(
        centerExtended.x, centerExtended.y,
        min(centerExtended.z + totalCarveMeters * 0.72 + dolineCarveStep * 1.4 + towerDissolutionSignal * resolutionScale,
            256.0),
        centerExtended.w);
}
