// Physical-geometric helpers for Operator 9 (KarstDissolutionPass):
// Organic polygonal cockpit dissolution (fengcong peak-clusters -> fenglin craggy conical spires), clustered
// multi-scale irregular funnel collapse dolines etched into eroded stratified limestone plateaus, and sinuous
// alluviated polje valley planation (Ford & Williams 2007 Ch. 9-10; Waltham 2008). ZERO straight knife-cut grids,
// ZERO smooth dough dumplings, ZERO perimeter moat. Strictly <= 250 lines, zero abbreviations.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Evaluates organic star-shaped strongly warped polygonal cockpit dissolution basins in [0, 1] via 3x3 irregular
// jittered centers + 3-octave Simplex lobe warping (produces sharp multi-peaked craggy residual ridges & conical
// fengcong/fenglin spires, NEVER straight grid cuts or smooth cubes!).
float evaluateOrganicCockpitBasinField(float2 domainHorizontalMeters, float spacingMeters, float azimuthRadians,
                                       uint seedSalt) {
    const float safeSpacing = max(spacingMeters, 220.0);
    // Heavy multi-scale organic domain warp breaks all lattice regularity into natural sinuous limestone valleys!
    const float2 organicWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * (0.62 / safeSpacing) + float2(1.9, -2.7), 3u,
                                      seedSalt ^ 0x29A1u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * (0.62 / safeSpacing) + float2(-3.1, 2.1), 3u,
                                      seedSalt ^ 0x5C83u)) *
                               (safeSpacing * 0.44);
    const float2 warped = domainHorizontalMeters + organicWarp;
    const float2 gridCoordinate = warped / safeSpacing;
    const int2 baseCell = int2(floor(gridCoordinate));

    float closestDistance = 4.0;
    float secondDistance = 4.0;
    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int2 cellIndex = baseCell + int2(offsetX, offsetY);
            const float2 jitter = hashLatticeCellUnitPair(cellIndex, seedSalt ^ 0x4E11u);
            const float2 center = float2(cellIndex) + float2(0.14, 0.14) + jitter * 0.72;
            const float2 delta = gridCoordinate - center;
            const float angle = azimuthRadians + (hashLatticeCellUnit(cellIndex, seedSalt ^ 0x9F13u) - 0.5) * 1.6;
            const float2 rotated = float2(delta.x * cos(angle) + delta.y * sin(angle),
                                          -delta.x * sin(angle) + delta.y * cos(angle));
            const float stretch = lerp(0.76, 1.32, hashLatticeCellUnit(cellIndex, seedSalt ^ 0xC21Du));
            const float distance = length(float2(rotated.x * stretch, rotated.y / stretch));
            if (distance < closestDistance) {
                secondDistance = closestDistance;
                closestDistance = distance;
            } else if (distance < secondDistance) {
                secondDistance = distance;
            }
        }
    }
    // Star-shaped cockpit depression peaks at cell interiors while sharp craggy residual peaks & saddles remain along
    // the irregular triple-junction boundaries (high edgeDistance -> steep conical peak; low closestDistance -> cockpit!).
    const float cockpitCore = 1.0 - smoothstep(0.16, 0.62, closestDistance);
    const float saddleCorridor = 1.0 - smoothstep(0.06, 0.42, secondDistance - closestDistance);
    return saturate(cockpitCore * 0.92 + saddleCorridor * 0.22);
}

// Evaluates one organic irregular terraced collapse amphitheater + its sinuous incised blind dry inlet valley
// draining uphill bedrock directly into the swallow-hole mouth (ZERO uniform golf-ball dimples!).
float evaluateCollapseBasinWithBlindValleyMeters(float2 domainHorizontalMeters, float2 basinCenterMeters,
                                                 float2 basinRadiiMeters, float rotationRadians,
                                                 float basinDepthMeters, float2 valleySourceMeters,
                                                 float valleyWidthMeters, float valleyDepthMeters, uint seedSalt) {
    // 1. Irregular fractured carbonate collapse basin with steep terraced walls & rough rubble-choked floor.
    const float2 relativeMeters = domainHorizontalMeters - basinCenterMeters;
    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 rotatedMeters =
        float2(relativeMeters.x * cosineAngle + relativeMeters.y * sineAngle,
               -relativeMeters.x * sineAngle + relativeMeters.y * cosineAngle);
    const float rimWarp =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0024 + basinCenterMeters * 0.0007, 3u,
                                      seedSalt ^ 0x714Du) *
        0.28;
    const float normalizedRadius = length(rotatedMeters / max(basinRadiiMeters, float2(48.0, 48.0))) + rimWarp;

    float collapseDepthMeters = 0.0;
    if (normalizedRadius < 1.15) {
        const float outerCliffWall = 1.0 - smoothstep(0.68, 1.08, normalizedRadius);
        const float innerStratifiedTier = 1.0 - smoothstep(0.32, 0.66, normalizedRadius);
        const float rubbleFloorNoise =
            evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0065 + float2(2.1, -1.7), 2u, seedSalt ^ 0x3D9Bu) *
            0.10;
        const float tieredProfile =
            saturate(outerCliffWall * 0.64 + innerStratifiedTier * 0.44 + rubbleFloorNoise * outerCliffWall);
        collapseDepthMeters = tieredProfile * basinDepthMeters;
    }

    // 2. Winding incised dry blind valley feeding downhill from valleySourceMeters straight into basinCenterMeters.
    const float2 valleyVector = basinCenterMeters - valleySourceMeters;
    const float valleyLength = max(length(valleyVector), 120.0);
    const float2 valleyTangent = valleyVector / valleyLength;
    const float2 valleyNormal = float2(-valleyTangent.y, valleyTangent.x);
    const float2 fromSource = domainHorizontalMeters - valleySourceMeters;
    const float alongFraction = dot(fromSource, valleyTangent) / valleyLength;

    float blindValleyDepthMeters = 0.0;
    if (alongFraction > -0.14 && alongFraction < 1.08) {
        const float meanderMeters =
            evaluateSimplexFractalNoise2D(float2(alongFraction * 2.5 + basinCenterMeters.x * 0.001, 1.7), 2u,
                                          seedSalt ^ 0x9B31u) *
            (valleyWidthMeters * 1.65);
        const float lateralDistance = abs(dot(fromSource, valleyNormal) - meanderMeters);
        const float localHalfWidth = valleyWidthMeters * lerp(0.62, 1.38, saturate(alongFraction));
        const float crossSection = pow(1.0 - smoothstep(localHalfWidth * 0.16, localHalfWidth * 1.40, lateralDistance), 1.25);
        const float headwaterFade = smoothstep(-0.10, 0.20, alongFraction) * (1.0 - smoothstep(0.92, 1.08, alongFraction));
        const float longitudinalDeepening = lerp(0.42, 1.0, saturate(alongFraction));
        blindValleyDepthMeters = crossSection * headwaterFade * longitudinalDeepening * valleyDepthMeters;
    }
    return max(collapseDepthMeters, blindValleyDepthMeters);
}

// 5 dramatic varied-scale geologically connected karst collapse monuments (1 giant compound tiankeng + 4 irregular
// funnel uvalas fed by winding dry blind valleys) — ZERO periodic polka-dot dimple fields!
float evaluateMonumentalPlateauCollapseDolinesMeters(float2 domainHorizontalMeters, float fractureSpacingMeters,
                                                     float maximumDepthMeters, float azimuthRadians, uint seedSalt) {
    if (maximumDepthMeters <= 0.1) {
        return 0.0;
    }
    const float scaleFactor = clamp(fractureSpacingMeters / 920.0, 0.72, 1.35);
    // 1. Giant compound tiankeng / collapse uvala (two fused terraced collapse bowls + winding blind inlet gorge!).
    const float tiankengPrimary = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-2420.0, -320.0), float2(520.0, 380.0) * scaleFactor, azimuthRadians + 0.28,
        maximumDepthMeters * 1.48, float2(-4380.0, -1340.0), 215.0 * scaleFactor, maximumDepthMeters * 0.88,
        seedSalt ^ 0x1A2Bu);
    const float tiankengSecondaryLobe = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-1960.0, -640.0), float2(320.0, 260.0) * scaleFactor, azimuthRadians - 0.65,
        maximumDepthMeters * 1.18, float2(-2680.0, -1840.0), 165.0 * scaleFactor, maximumDepthMeters * 0.64,
        seedSalt ^ 0x2B3Cu);

    // 2. Large elongated southern compound uvala fed by a sinuous dry blind valley from the SW upland.
    const float southCompoundUvala = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-1860.0, 1740.0), float2(410.0, 275.0) * scaleFactor, azimuthRadians + 0.54,
        maximumDepthMeters * 1.24, float2(-3960.0, 2640.0), 195.0 * scaleFactor, maximumDepthMeters * 0.76,
        seedSalt ^ 0x4C5Du);

    // 3. Steep northern collapse sinkhole fed by a curving blind gully descending from the NW plateau crest.
    const float northCollapseSink = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-2860.0, -2420.0), float2(315.0, 240.0) * scaleFactor, azimuthRadians - 0.42,
        maximumDepthMeters * 1.14, float2(-4360.0, -3340.0), 165.0 * scaleFactor, maximumDepthMeters * 0.66,
        seedSalt ^ 0x6E7Fu);

    // 4. Mid-western asymmetric funnel doline with short incised blind swallow-hole channel.
    const float westFunnelDoline = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-3420.0, 760.0), float2(265.0, 205.0) * scaleFactor, azimuthRadians + 1.12,
        maximumDepthMeters * 1.02, float2(-4580.0, 160.0), 145.0 * scaleFactor, maximumDepthMeters * 0.58,
        seedSalt ^ 0x8A91u);

    // 5. Southern escarpment blind-valley sinkhole notch.
    const float southNotchDoline = evaluateCollapseBasinWithBlindValleyMeters(
        domainHorizontalMeters, float2(-2540.0, 3160.0), float2(280.0, 210.0) * scaleFactor, azimuthRadians - 0.95,
        maximumDepthMeters * 0.96, float2(-4160.0, 3780.0), 145.0 * scaleFactor, maximumDepthMeters * 0.54,
        seedSalt ^ 0xA3C5u);

    return max(max(max(tiankengPrimary, tiankengSecondaryLobe), max(southCompoundUvala, northCollapseSink)),
               max(westFunnelDoline, southNotchDoline));
}

void evaluateKarstDissolutionStep(float2 domainHorizontalMeters, float centerElevationMeters, float4 centerMaterial,
                                  float4 centerExtended, float2 gradientEastSouth, float localSlopeMagnitude,
                                  float averageNeighborElevation, float edgeBorderFade, bool isFineLevel,
                                  MesoExtendedOperatorUniforms uniforms, out float nextElevationMetersOut,
                                  out float4 nextMaterialOut, out float4 nextExtendedOut) {
    const float operatorWeight = uniforms.cellSpacingDomainWeightAndFlags.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;
    const float solubleHardnessThreshold = uniforms.karstHardnessAndFractures.x;
    const float fractureSpacingMeters = uniforms.karstHardnessAndFractures.y;
    const float fractureAzimuthRadians = uniforms.karstHardnessAndFractures.z;
    const float dissolutionRate = uniforms.karstHardnessAndFractures.w;
    const float dolineCollapseDepthMeters = uniforms.karstDolineTowerAndPolje.x;
    const float towerReliefPreservation = uniforms.karstDolineTowerAndPolje.y;
    const float poljeBaseElevationMeters = uniforms.karstDolineTowerAndPolje.z;
    const float standingWaterDatumMeters = uniforms.karstDolineTowerAndPolje.w;
    const float resolutionScale = isFineLevel ? 0.24 : 1.0;

    const float heightAbovePoljeMeters = max(centerElevationMeters - poljeBaseElevationMeters, 0.0);
    const float abovePoljeGate = smoothstep(4.0, 24.0, heightAbovePoljeMeters);
    const float carbonateSolubility =
        smoothstep(solubleHardnessThreshold - 0.26, solubleHardnessThreshold + 0.08, centerMaterial.x);

    // 1. Multi-scale organic polygonal cockpit dissolution (fengcong peak-clusters -> jagged fenglin conical spires!).
    const float primaryCockpits = evaluateOrganicCockpitBasinField(
        domainHorizontalMeters, fractureSpacingMeters, fractureAzimuthRadians, seedSalt ^ 0x1123u);
    const float secondaryCockpits = evaluateOrganicCockpitBasinField(
        domainHorizontalMeters + float2(340.0, -290.0), fractureSpacingMeters * 0.62, fractureAzimuthRadians + 0.92,
        seedSalt ^ 0x4489u);
    const float combinedCockpit = saturate(primaryCockpits * 0.78 + secondaryCockpits * 0.42);

    // Plateau bench (West/SW higher caprock hardness) stays an eroded rocky sinkhole plateau; peak-cluster belt
    // (North/East) dissolves deep cockpits down to polje base level, leaving craggy jagged conical spires!
    const float plateauBenchZone = smoothstep(0.77, 0.86, centerMaterial.x);
    const float peakClusterZone = 1.0 - plateauBenchZone;
    const float spireCoreShield = (1.0 - smoothstep(0.18, 0.66, combinedCockpit)) * towerReliefPreservation;

    const float cockpitDissolution =
        combinedCockpit * (1.0 - spireCoreShield * 0.90) * peakClusterZone * dissolutionRate * 10.5;
    // Basal widening around spire toes steepens conical peak walls cleanly into the flat winding polje valley.
    const float basalUndercut =
        smoothstep(6.0, 62.0, heightAbovePoljeMeters) * (1.0 - smoothstep(62.0, 180.0, heightAbovePoljeMeters)) *
        smoothstep(0.28, 0.72, combinedCockpit) * peakClusterZone * dissolutionRate * 4.8;

    // 2. 5 monumental varied-scale karst collapse features + incised dry blind valleys strictly on elevated plateau!
    const float elevatedRockGate = smoothstep(32.0, 96.0, heightAbovePoljeMeters);
    const float monumentalDolines = evaluateMonumentalPlateauCollapseDolinesMeters(
        domainHorizontalMeters, fractureSpacingMeters, dolineCollapseDepthMeters, fractureAzimuthRadians,
        seedSalt ^ 0x1A2Bu);
    const float targetDolineDepth = monumentalDolines * elevatedRockGate * plateauBenchZone;
    const float dolineCarveStep = max(targetDolineDepth - centerExtended.z * 0.34, 0.0) * 0.32;

    // 3. Craggy limestone rock articulation & fine-level vertical rillenkarren dissolution gullies (zero smooth putty!).
    float cragAndFluteCarve = 0.0;
    if (isFineLevel && localSlopeMagnitude > 0.24) {
        const float verticalFlute = evaluateFlowAlignedConcaveChute2D(
            domainHorizontalMeters, gradientEastSouth, 52.0, 1.55, 1.75, seedSalt ^ 0x9931u);
        const float3 cragRidge = evaluateErodedRidgedMultifractal2D(
            domainHorizontalMeters, 0.0022, 3u, 2.05, 0.50, 0.20, 0.68, 0.26, 0.42, seedSalt ^ 0x7E41u);
        cragAndFluteCarve =
            (verticalFlute * 2.8 + (1.0 - cragRidge.x) * 2.4) * smoothstep(0.24, 0.88, localSlopeMagnitude) *
            abovePoljeGate;
    }

    const float totalCarveMeters =
        min((cockpitDissolution + basalUndercut + dolineCarveStep + cragAndFluteCarve) * carbonateSolubility *
                abovePoljeGate * operatorWeight * resolutionScale * edgeBorderFade,
            max(heightAbovePoljeMeters, 0.0));

    // Gentle alluviated polje floor smoothing strictly on DRY corridors (never alters sunken watercourse/lake bed!).
    const float dryPoljeFloorMask =
        (1.0 - smoothstep(1.5, 12.0, heightAbovePoljeMeters)) *
        smoothstep(standingWaterDatumMeters + 2.5, standingWaterDatumMeters + 5.5, centerElevationMeters);
    const float poljeFlattenDelta =
        (lerp(averageNeighborElevation, poljeBaseElevationMeters, 0.22) - centerElevationMeters) *
        dryPoljeFloorMask * 0.18 * operatorWeight * resolutionScale * edgeBorderFade;

    nextElevationMetersOut = max(centerElevationMeters - totalCarveMeters + poljeFlattenDelta, 24.0);
    const float insolubleResidueDelta = totalCarveMeters * 0.12 * dryPoljeFloorMask;
    nextMaterialOut = float4(centerMaterial.x, centerMaterial.y,
                             min(centerMaterial.z + insolubleResidueDelta, 64.0), centerMaterial.w);
    nextExtendedOut = float4(centerExtended.x, centerExtended.y,
                             min(centerExtended.z + totalCarveMeters * 0.72 + dolineCarveStep * 1.4, 256.0),
                             centerExtended.w);
}
