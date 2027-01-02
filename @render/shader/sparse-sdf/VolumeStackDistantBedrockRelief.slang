// Cohesive analytical Nyquist-bandlimited distant bedrock relief library (287 lines) shared across Band B/C GPU
// Terrain Meshlets (weight 1.0) and Band A Sparse SDF outer crossfade (weight 1.0 - bandACarvingEnvelope over
// 100..130 m): evaluates organically warped non-periodic rock fracture planes, strike-modulated stratigraphic bedding
// ledges, and multi-scale vertical folded crag-rib buttresses purely from VolumeStack recipe & clipmap state.
#pragma once

#include "sparse-sdf/VolumeStackFastResolveOptics.slang"

float evaluateDistantNyquistWeight(float featureScaleMeters, float pixelConeRadiusMeters) {
    return 1.0 - smoothstep(0.24 * featureScaleMeters, 0.64 * featureScaleMeters, max(pixelConeRadiusMeters, 1.0e-4));
}

void accumulateOrganicCleavageFractureScale(
    SparseSdfGridUniforms grid, float3 hitChartPointMeters, float3 domainWarpChartMeters, float3 normalZeroChart,
    float3 normalOneChart, float3 normalTwoChart, float blockScaleMeters, float pixelConeRadiusMeters,
    float scaleWeight, uint planetSeed, uint scaleSalt, inout float3 normalSlopeChartInOut,
    inout float curvatureDeltaInOut, inout float fractureProximityInOut, inout float blockAlbedoWeightSumInOut,
    inout float blockAlbedoAccumulationInOut, inout float blockTintAccumulationInOut
) {
    const float nyquistWeight = evaluateDistantNyquistWeight(blockScaleMeters, pixelConeRadiusMeters) * scaleWeight;
    if (nyquistWeight <= 1.0e-3) {
        return;
    }

    // Irregular spacing ratios + strong continuous 3D domain warp prevent regular diamond waffle patterns on cliffs.
    const CleavagePlaneAxis axisZero = buildWorldLockedCleavagePlaneAxis(grid, normalZeroChart, blockScaleMeters * 0.82);
    const CleavagePlaneAxis axisOne = buildWorldLockedCleavagePlaneAxis(grid, normalOneChart, blockScaleMeters * 1.29);
    const CleavagePlaneAxis axisTwo = buildWorldLockedCleavagePlaneAxis(grid, normalTwoChart, blockScaleMeters * 1.73);
    const float3 spacingMeters = float3(axisZero.spacingMeters, axisOne.spacingMeters, axisTwo.spacingMeters);

    const float3 warpedPointChart = hitChartPointMeters + domainWarpChartMeters;
    const float3 localWorldPoint =
        grid.anchorWorldFractionAndSeedHigh.xyz +
        warpedPointChart.x * grid.chartEastWorldAndRadius.xyz +
        warpedPointChart.y * grid.chartUpWorldAndBandACutout.xyz +
        warpedPointChart.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 cleavageCoordinate = float3(
        axisZero.anchorCycles + dot(localWorldPoint, axisZero.worldNormalUnit) * axisZero.inverseSpacingMeters,
        axisOne.anchorCycles + dot(localWorldPoint, axisOne.worldNormalUnit) * axisOne.inverseSpacingMeters,
        axisTwo.anchorCycles + dot(localWorldPoint, axisTwo.worldNormalUnit) * axisTwo.inverseSpacingMeters);

    const int3 localBlockCell = int3(floor(cleavageCoordinate));
    const int3 blockCell =
        int3(axisZero.anchorCellIndex, axisOne.anchorCellIndex, axisTwo.anchorCellIndex) + localBlockCell;
    const float3 localFraction = cleavageCoordinate - float3(localBlockCell);
    const float3 edgeSignedUnit = localFraction - float3(0.5, 0.5, 0.5);
    const float3 distanceToPlaneMeters = (float3(0.5, 0.5, 0.5) - abs(edgeSignedUnit)) * spacingMeters;
    const float3 edgeSign = float3(edgeSignedUnit.x >= 0.0 ? 1.0 : -1.0, edgeSignedUnit.y >= 0.0 ? 1.0 : -1.0,
                                   edgeSignedUnit.z >= 0.0 ? 1.0 : -1.0);

    // Single 3D value+gradient noise lookup replaces 7 separate 3D noise calls (7x less ALU/hashing in Visibility Resolve)
    // while driving smooth organic joint persistence, continuous rock-zone facet tilt, and mineral tone variation!
    const float4 zoneNoise =
        evaluateExactWorldLockedNoiseValueAndGradientChart(grid, warpedPointChart, blockScaleMeters * 1.65,
                                                           scaleSalt ^ 0x46414335u);
    const float3 normalizedZoneGradient = clamp(zoneNoise.yzw * (blockScaleMeters * 0.85), float3(-1.0), float3(1.0));
    const float3 jointPersistence = saturate(float3(0.55, 0.55, 0.55) + normalizedZoneGradient * 0.72);
    const float bevelWidthMeters = clamp(blockScaleMeters * 0.16, 0.36, 3.6);
    const float3 bevelBand =
        (1.0 - smoothstep(0.0, bevelWidthMeters, distanceToPlaneMeters)) *
        smoothstep(0.0, bevelWidthMeters * 0.28, distanceToPlaneMeters) * jointPersistence;
    const float3 grooveProfile =
        (1.0 - smoothstep(0.0, bevelWidthMeters * 0.56, distanceToPlaneMeters)) * jointPersistence;

    const float3 smoothFacetTilt =
        float3(normalizedZoneGradient.y, normalizedZoneGradient.z, normalizedZoneGradient.x) * 0.15;
    normalSlopeChartInOut +=
        (normalZeroChart * (smoothFacetTilt.x + bevelBand.x * edgeSign.x * 0.19) +
         normalOneChart * (smoothFacetTilt.y + bevelBand.y * edgeSign.y * 0.17) +
         normalTwoChart * (smoothFacetTilt.z + bevelBand.z * edgeSign.z * 0.15)) *
        nyquistWeight;

    const float maximumGroove = max(grooveProfile.x, max(grooveProfile.y, grooveProfile.z));
    const float maximumBevelShoulder = max(bevelBand.x, max(bevelBand.y, bevelBand.z));
    fractureProximityInOut = max(fractureProximityInOut, maximumGroove * 0.44 * nyquistWeight);
    curvatureDeltaInOut += (0.24 * maximumBevelShoulder - 0.34 * maximumGroove) * nyquistWeight;

    const float smoothBlockTone = saturate(0.5 + 0.42 * zoneNoise.x);
    blockAlbedoAccumulationInOut += lerp(0.90, 1.11, smoothBlockTone) * nyquistWeight;
    blockTintAccumulationInOut += lerp(-0.22, 0.22, smoothBlockTone) * nyquistWeight;
    blockAlbedoWeightSumInOut += nyquistWeight;
}

void accumulateOrganicStratigraphicLedgeScale(
    float warpedStratigraphicDepthMeters, float3 stratigraphicGradientUnit, float strikePersistenceWeight,
    float beddingSpacingMeters, float pixelConeRadiusMeters, float beddingStrength, float horizonHardness,
    uint planetSeed, uint scaleSalt, inout float3 normalSlopeChartInOut, inout float curvatureDeltaInOut,
    inout float fractureProximityInOut, inout float recessOcclusionInOut, inout float albedoFactorInOut
) {
    const float nyquistWeight =
        evaluateDistantNyquistWeight(beddingSpacingMeters, pixelConeRadiusMeters) * beddingStrength *
        strikePersistenceWeight;
    if (nyquistWeight <= 1.0e-3) {
        return;
    }
    const float scaledDepth = warpedStratigraphicDepthMeters / max(beddingSpacingMeters, 0.5);
    const int bedIndex = int(floor(scaledDepth));
    const float localPhase = scaledDepth - float(bedIndex);
    const float bedHash = hashPrismaticCellUnitFloat(int3(bedIndex, 17, 31), planetSeed ^ scaleSalt);
    const float resistantContrast = lerp(0.35, 1.15, bedHash) * (0.52 + 0.48 * saturate(horizonHardness));

    // Asymmetric weathered ledge profile modulated along strike so layers pinch and break instead of lathe-ringing.
    const float benchLipBand =
        smoothstep(0.03, 0.16, localPhase) * (1.0 - smoothstep(0.22, 0.48, localPhase));
    const float undercutRecessBand =
        smoothstep(0.66, 0.86, localPhase) * (1.0 - smoothstep(0.92, 1.0, localPhase));
    const float normalTiltScalar = (benchLipBand * 0.34 - undercutRecessBand * 0.40) * resistantContrast * nyquistWeight;
    normalSlopeChartInOut += stratigraphicGradientUnit * normalTiltScalar;
    curvatureDeltaInOut += (0.24 * benchLipBand - 0.30 * undercutRecessBand) * resistantContrast * nyquistWeight;
    fractureProximityInOut = max(fractureProximityInOut, undercutRecessBand * 0.36 * resistantContrast * nyquistWeight);
    recessOcclusionInOut = max(recessOcclusionInOut, undercutRecessBand * 0.42 * resistantContrast * nyquistWeight);
    albedoFactorInOut *= lerp(1.0, lerp(0.93, 1.07, bedHash), 0.48 * nyquistWeight);
}

void accumulateFoldedCragButtressOctave(
    SparseSdfGridUniforms grid, float3 stretchedCragPointMeters, float verticalStretchFactor, float wavelengthMeters,
    float pixelConeRadiusMeters, float octaveWeight, float slopeScale, float curvatureScale, float creaseStrength,
    float foldSoftness, uint seedSalt, inout float3 normalSlopeChartInOut, inout float curvatureDeltaInOut,
    inout float fractureProximityInOut
) {
    const float nyquistWeight = evaluateDistantNyquistWeight(wavelengthMeters, pixelConeRadiusMeters) * octaveWeight;
    if (nyquistWeight <= 1.0e-3) {
        return;
    }
    const float4 ribField =
        evaluateExactWorldLockedNoiseValueAndGradientChart(grid, stretchedCragPointMeters, wavelengthMeters, seedSalt);
    const float smoothFold = sqrt(ribField.x * ribField.x + foldSoftness);
    const float3 foldedGradient =
        (-ribField.x / smoothFold) * float3(ribField.y, ribField.z * verticalStretchFactor, ribField.w);
    normalSlopeChartInOut += foldedGradient * (slopeScale * nyquistWeight);
    curvatureDeltaInOut += clamp((0.35 - smoothFold) * curvatureScale, -0.45, 0.45) * nyquistWeight;
    if (creaseStrength > 1.0e-3) {
        fractureProximityInOut =
            max(fractureProximityInOut, (1.0 - smoothstep(0.0, 0.22, smoothFold)) * creaseStrength * nyquistWeight);
    }
}

// Applies Nyquist-gated analytical distant bedrock structure symmetrically across Band B/C and the Band A outer collar.
void applyDistantBedrockRelief3D(
    SparseSdfGridUniforms grid, float3 hitChartPointMeters, float pixelConeRadiusMeters,
    GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe, StratigraphicWarpSample warpSample,
    StratigraphicHorizonSample horizonSample, float reliefActivationWeight, inout float3 hitChartNormalUnitInOut,
    inout float analyticalScaledCurvatureInOut, inout FractureBreakupResult fractureResultInOut,
    inout float recessOcclusionWeightInOut
) {
    const float clampedActivation = saturate(reliefActivationWeight);
    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    // Gate distant analytical bedrock cleavage & crag ribs strictly to steep exposed bare slopes (attenuated by
    // soil/vegetation cover) so rolling hills never pick up artificial 20 m boxy waffle facets over real Meso relief.
    const float vegetationCover = saturate(columnContext.surficialThicknesses.z) * (1.0 - smoothstep(0.42, 0.82, slopeGradient));
    const float drySlopeGate =
        clampedActivation * stackWeight * (1.0 - saturate(columnContext.macroCoupling.x)) *
        smoothstep(0.40, 0.92, slopeGradient) * (1.0 - 0.85 * vegetationCover);
    if (drySlopeGate <= 1.0e-3) {
        return;
    }

    const float iceColdGate = 1.0 - smoothstep(270.0, 276.0, columnContext.tectonicAndClimate.z);
    const float activeGlacialIceMask =
        smoothstep(0.05, 0.55, max(recipe.pass5Cryosphere.y, 0.0) * saturate(columnContext.macroCoupling.z)) *
        iceColdGate;
    const float exposedBedrockGate = drySlopeGate * (1.0 - 0.78 * activeGlacialIceMask);
    if (exposedBedrockGate <= 1.0e-3) {
        return;
    }

    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    float3 normalSlopeChart = float3(0.0, 0.0, 0.0);
    float curvatureDelta = 0.0;
    float distantFractureProximity = warpSample.faultProximity * clampedActivation;
    float distantRecessOcclusion = 0.0;
    float blockAlbedoWeightSum = 0.0;
    float blockAlbedoAccumulation = 0.0;
    float blockTintAccumulation = 0.0;
    float strataAlbedoFactor = 1.0;

    // 1. Organically warped 3-axis structural rock cleavage facets & joints (zero regular diamond grids).
    const float facetedRecipeStrength = max(saturate(recipe.pass4FacetedAndMegablocks.x),
                                            smoothstep(0.42, 1.05, slopeGradient) * 0.45);
    const float facetedWeight = facetedRecipeStrength * (1.0 - 0.75 * columnarWeight) * exposedBedrockGate;
    const float baseBlockScaleMeters = clamp(recipe.pass4FacetedAndMegablocks.y, 2.8, 9.0);
    const float broadBlockScaleMeters = baseBlockScaleMeters * 3.2;
    const bool anyCleavageActive =
        facetedWeight > 1.0e-3 &&
        (evaluateDistantNyquistWeight(broadBlockScaleMeters, pixelConeRadiusMeters) * facetedWeight > 1.0e-3);
    if (anyCleavageActive) {
        const float2 rawStrike = columnContext.axesChartVectors.xy;
        const float strikeLength = length(rawStrike);
        const float2 strikeHorizontal = strikeLength > 1.0e-4 ? (rawStrike / strikeLength) : float2(1.0, 0.0);
        const float2 dipHorizontal = float2(-strikeHorizontal.y, strikeHorizontal.x);
        const float3 strikeUnit = float3(strikeHorizontal.x, 0.0, strikeHorizontal.y);
        const float3 dipUnit = float3(dipHorizontal.x, 0.0, dipHorizontal.y);
        const float3 normalZero = normalize(dipUnit * 0.64 + float3(0.0, 0.72, 0.0) + strikeUnit * 0.26);
        const float3 normalOne = normalize(-dipUnit * 0.52 + float3(0.0, 0.64, 0.0) + strikeUnit * 0.56);
        const float3 normalTwo = normalize(dipUnit * 0.42 + float3(0.0, -0.22, 0.0) + strikeUnit * 0.88);
        const float4 broadWarpSample =
            evaluateExactWorldLockedNoiseValueAndGradientChart(grid, hitChartPointMeters, 42.0, 0x46414361u);
        const float3 broadWarpChart = clamp(broadWarpSample.yzw * 36.0, float3(-1.0), float3(1.0)) * 4.8;
        accumulateOrganicCleavageFractureScale(
            grid, hitChartPointMeters, broadWarpChart * 0.65, normalZero, normalOne, normalTwo,
            baseBlockScaleMeters, pixelConeRadiusMeters, facetedWeight, planetSeed, 0x46414331u, normalSlopeChart,
            curvatureDelta, distantFractureProximity, blockAlbedoWeightSum, blockAlbedoAccumulation,
            blockTintAccumulation);
        accumulateOrganicCleavageFractureScale(
            grid, hitChartPointMeters, broadWarpChart * 1.35, normalZero, normalOne, normalTwo,
            broadBlockScaleMeters, pixelConeRadiusMeters, facetedWeight * 0.82, planetSeed, 0x46414371u,
            normalSlopeChart, curvatureDelta, distantFractureProximity, blockAlbedoWeightSum, blockAlbedoAccumulation,
            blockTintAccumulation);
    }

    // 2. Strike-modulated warped stratigraphic bedding ledges (broken weathered benches instead of uniform lathe rings).
    const float strataRecipeSignal = saturate(
        max(recipe.pass2Horizons.w * 1.4,
            max(recipe.pass2And3Carving.z, recipe.pass2And3Carving.w) * 1.2 + 0.32));
    const float beddingStrength = strataRecipeSignal * (1.0 - 0.70 * columnarWeight) * exposedBedrockGate;
    const float mesoBedSpacingMeters = clamp(recipe.pass2Horizons.y * 1.25, 2.8, 8.0);
    if (beddingStrength > 1.0e-3 &&
        evaluateDistantNyquistWeight(mesoBedSpacingMeters * 3.1, pixelConeRadiusMeters) * beddingStrength > 1.0e-3) {
        const float3 rawStratigraphicGradient = warpSample.stratigraphicGradientChart;
        const float stratigraphicGradientLength = length(rawStratigraphicGradient);
        const float3 stratigraphicGradientUnit =
            stratigraphicGradientLength > 1.0e-4 ? (rawStratigraphicGradient / stratigraphicGradientLength)
                                                 : float3(0.0, 1.0, 0.0);
        const float4 strataWarpField =
            evaluateExactWorldLockedNoiseValueAndGradientChart(grid, hitChartPointMeters, 38.0, 0x53545241u);
        const float strataLateralWarpMeters = strataWarpField.x * 4.2;
        const float strikePersistence = saturate(0.60 + 0.55 * clamp(strataWarpField.y * 30.0, -1.0, 1.0));
        const float warpedStratigraphicDepth =
            warpSample.stratigraphicDepthBelowReferenceMeters + strataLateralWarpMeters;
        accumulateOrganicStratigraphicLedgeScale(
            warpedStratigraphicDepth, stratigraphicGradientUnit, strikePersistence, mesoBedSpacingMeters,
            pixelConeRadiusMeters, beddingStrength, horizonSample.hardness, planetSeed, 0x53545231u, normalSlopeChart,
            curvatureDelta, distantFractureProximity, distantRecessOcclusion, strataAlbedoFactor);
        accumulateOrganicStratigraphicLedgeScale(
            warpedStratigraphicDepth, stratigraphicGradientUnit, lerp(0.55, 1.0, strikePersistence),
            mesoBedSpacingMeters * 3.1, pixelConeRadiusMeters, beddingStrength * 0.80, horizonSample.hardness,
            planetSeed, 0x53545232u, normalSlopeChart, curvatureDelta, distantFractureProximity, distantRecessOcclusion,
            strataAlbedoFactor);
    }

    // 3. Multi-scale vertical/oblique folded crag-rib buttresses (10 m, 24 m, 64 m) sculpt rugged geological massifs.
    const float3 fineCragPoint = float3(hitChartPointMeters.x, hitChartPointMeters.y * 0.45, hitChartPointMeters.z);
    accumulateFoldedCragButtressOctave(
        grid, fineCragPoint, 0.45, 10.5, pixelConeRadiusMeters, exposedBedrockGate, 2.5, 0.72, 0.30, 0.050,
        0x43524146u, normalSlopeChart, curvatureDelta, distantFractureProximity);
    const float3 broadCragPoint = float3(hitChartPointMeters.x, hitChartPointMeters.y * 0.36, hitChartPointMeters.z);
    accumulateFoldedCragButtressOctave(
        grid, broadCragPoint, 0.36, 24.0, pixelConeRadiusMeters, exposedBedrockGate, 5.4, 0.78, 0.34, 0.055,
        0x43524147u, normalSlopeChart, curvatureDelta, distantFractureProximity);
    accumulateFoldedCragButtressOctave(
        grid, broadCragPoint, 0.36, 64.0, pixelConeRadiusMeters, exposedBedrockGate, 10.5, 0.60, 0.18, 0.065,
        0x42555454u, normalSlopeChart, curvatureDelta, distantFractureProximity);

    // 4. Bounded tangent-plane normal perturbation (zero backfacing inversions, crisp sunlit crag relief).
    const float3 baseNormalUnit = hitChartNormalUnitInOut;
    const float3 tangentPerturbation = normalSlopeChart - baseNormalUnit * dot(normalSlopeChart, baseNormalUnit);
    const float perturbationMagnitude = length(tangentPerturbation);
    const float maximumDeflection = 0.44 * exposedBedrockGate;
    if (perturbationMagnitude > 1.0e-4) {
        const float clampedDeflection = min(perturbationMagnitude, maximumDeflection);
        hitChartNormalUnitInOut =
            normalize(baseNormalUnit - tangentPerturbation * (clampedDeflection / perturbationMagnitude));
    }

    analyticalScaledCurvatureInOut = clamp(analyticalScaledCurvatureInOut + curvatureDelta, -1.5, 1.5);
    fractureResultInOut.fractureProximity =
        saturate(max(fractureResultInOut.fractureProximity, distantFractureProximity));
    recessOcclusionWeightInOut = max(recessOcclusionWeightInOut, distantRecessOcclusion);

    const float exposedMaskTarget =
        max(facetedWeight * 0.85, exposedBedrockGate * smoothstep(0.48, 0.95, slopeGradient) * 0.65);
    fractureResultInOut.exposedBlockRockMask = max(fractureResultInOut.exposedBlockRockMask, exposedMaskTarget);
    if (blockAlbedoWeightSum > 1.0e-3) {
        const float meanBlockAlbedo = (blockAlbedoAccumulation / blockAlbedoWeightSum) * strataAlbedoFactor;
        const float meanBlockTint = blockTintAccumulation / blockAlbedoWeightSum;
        const float opticalBlend = saturate(clampedActivation * exposedBedrockGate);
        fractureResultInOut.blockAlbedoModulation =
            lerp(fractureResultInOut.blockAlbedoModulation, meanBlockAlbedo, opticalBlend);
        fractureResultInOut.blockMineralTintBias =
            lerp(fractureResultInOut.blockMineralTintBias, meanBlockTint, opticalBlend);
    } else if (abs(strataAlbedoFactor - 1.0) > 1.0e-3) {
        fractureResultInOut.blockAlbedoModulation *= lerp(1.0, strataAlbedoFactor, clampedActivation);
    }
}
