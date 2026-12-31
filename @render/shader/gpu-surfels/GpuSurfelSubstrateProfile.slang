// Cohesive data-driven SurficialSubstrate -> 3D Surfel synthesis header (270 lines): evaluates continuous foliage tuft,
// cushion organic, granular clast, and surface mat propensities solely from conserved VolumeStack mantle properties and
// ColumnContextClipmap physical fields (zero hardcoded biome/material branches).
// References: Kokaly et al. (2017); Lekner & Dorf (1988); Bonan (2008); Selby (1993) (docs/credits.md).
#pragma once

#include "gpu-surfels/GpuSurfelShared.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"

float evaluateSurfelHashUnitFloat(uint seedWord) {
    return float(hashSparseSdfInteger(seedWord) & 0x00FFFFFFu) * (1.0 / 16777215.0);
}

bool synthesizeDataDrivenSurfelAtSurface(
    SparseSdfGridUniforms gridUniforms, float3 surfaceChartMeters, float3 surfaceChartNormalUnit, uint ringIndex,
    uint deterministicCellSeed, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe stackRecipe,
    VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex, out UnpackedGpuSurfel surfelOut
) {
    surfelOut.chartPositionMeters = surfaceChartMeters;
    surfelOut.chartNormalUnit = surfaceChartNormalUnit;
    surfelOut.radiusMeters = 0.06;
    surfelOut.aspectRatio = 1.0;
    surfelOut.azimuthRadians = 0.0;
    surfelOut.shapeProfileCode = gpuSurfelShapeProfileCushion;
    surfelOut.ringIndex = ringIndex;
    surfelOut.organicFoliage = false;
    surfelOut.active = false;
    surfelOut.linearAlbedoRgb = float3(0.1, 0.1, 0.1);
    surfelOut.roughness = 0.85;
    surfelOut.complianceOrWetness = 0.0;

    // Respect the exact VolumeStack landform-stack weight so explicit uniform optical slabs never receive fabricated surfels.
    const float landformStackWeight = saturate(columnContext.gatesAndExposure.z);
    if (landformStackWeight <= 1.0e-3) {
        return false;
    }

    // Steep overhangs and ceilings carry zero loose surficial micro-cover.
    const float upwardFacingCosine = surfaceChartNormalUnit.y;
    if (upwardFacingCosine < 0.24) {
        return false;
    }

    const uint columnFlags = (columnContext.packedMetadata >> 24u) & 0xFFu;
    const bool isMoltenPlate = (columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u;
    const bool hasActiveFluid = (columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u;
    const float lapseRateKelvinPerMeter = max(gridUniforms.activeBrickVerticalBoundsAndLapseRate.w, 0.0);
    const float temperatureKelvin = max(
        columnContext.tectonicAndClimate.z -
            lapseRateKelvinPerMeter * (surfaceChartMeters.y - columnContext.elevationAndWater.y),
        50.0);
    if (isMoltenPlate || temperatureKelvin > 580.0) {
        return false;
    }

    const float waterDepthMeters =
        hasActiveFluid ? max(columnContext.elevationAndWater.z - surfaceChartMeters.y, 0.0) : 0.0;
    if (waterDepthMeters > 0.75) {
        return false;
    }

    // Evaluate continuous VolumeStack mantle optics once at the exact projected SDF isosurface point.
    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float columnSlopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseColumnSlopeMagnitude = rsqrt(1.0 + columnSlopeGradient * columnSlopeGradient);
    const float baseSignedDistanceMeters =
        (surfaceChartMeters.y - solidBedElevationMeters) * inverseColumnSlopeMagnitude;
    const StratigraphicWarpSample warpSample =
        evaluateStratigraphicWarp3D(gridUniforms, surfaceChartMeters, columnContext, stackRecipe, 0.12);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, stackRecipe,
        warpSample.stratigraphicDepthBelowReferenceMeters, 0.12);
    const DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        gridUniforms, surfaceChartMeters, baseSignedDistanceMeters, columnContext, stackRecipe, warpSample,
        horizonSample, 1.0);
    const FractureBreakupResult fractureResult = evaluateFractureBreakup3D(
        gridUniforms, surfaceChartMeters, erosionResult.signedDistanceMeters, columnContext, stackRecipe, warpSample,
        horizonSample, 1.0);
    const SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        gridUniforms, surfaceChartMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext,
        stackRecipe, horizonSample, erosionResult, fractureResult, 1.0, true, float4(-1.0, 0.0, 0.0, 0.0),
        surfaceChartNormalUnit);

    const float trueSlopeTangent = length(surfaceChartNormalUnit.xz) / max(upwardFacingCosine, 0.10);
    const float vegetationCover = saturate(columnContext.surficialThicknesses.z);
    const float soilRetention = saturate(columnContext.gatesAndExposure.x);
    const float soilThicknessMeters = max(columnContext.surficialThicknesses.x, 0.0);
    const float snowIceCover = saturate(mantleResult.snowIceCover);
    const float wetness = saturate(mantleResult.wetness);
    const float debrisCover = saturate(columnContext.macroCoupling.y);
    const float brittleDamage = saturate(columnContext.tectonicAndClimate.y);
    const float fluidMask = saturate(columnContext.macroCoupling.x);
    const float submergenceGate = 1.0 - smoothstep(0.02, 0.14, waterDepthMeters);
    const float temperateOrganicGate =
        smoothstep(268.0, 279.0, temperatureKelvin) * (1.0 - smoothstep(314.0, 326.0, temperatureKelvin));
    const float gentleSlopeGate = smoothstep(0.56, 0.84, upwardFacingCosine);
    const float reposeSlopeGate = smoothstep(0.32, 0.66, upwardFacingCosine);
    const float exposedBlockCapAllowance = smoothstep(0.84, 0.96, upwardFacingCosine) * 0.22;
    const float exposedBlockWallSuppression =
        1.0 - saturate(fractureResult.exposedBlockRockMask) * (0.96 - exposedBlockCapAllowance);

    // World-locked multi-scale organic patch fields create cohesive natural drifts, cushions, and scree pockets.
    const float macroPatch =
        0.5 + 0.5 * evaluateWorldLockedNoiseSigned(gridUniforms, surfaceChartMeters, 4.2, 0x51A2C3u);
    const float mediumPatch =
        0.5 + 0.5 * evaluateWorldLockedNoiseSigned(gridUniforms, surfaceChartMeters, 1.35, 0x94B7E1u);
    const float finePatch =
        0.5 + 0.5 * evaluateWorldLockedNoiseSigned(gridUniforms, surfaceChartMeters, 0.48, 0xC83F29u);

    const SurfaceMatterOpticalRow substrateMatterRow = lookupSurfaceMatterOpticalRow(mantleResult.primaryMatterClass);
    const float organicTurfAffinity =
        saturate(vegetationCover * 1.18 + substrateMatterRow.organicCoverAffinity) *
        temperateOrganicGate * (1.0 - snowIceCover) * submergenceGate * exposedBlockWallSuppression;

    // 1. Slender compliant foliage tufts (grasses, sedges, ferns on vegetated humus slopes & ledges).
    const float foliageTuftWeight =
        organicTurfAffinity * saturate(soilRetention * 0.88 + smoothstep(0.06, 0.42, soilThicknessMeters) * 0.48) *
        gentleSlopeGate * (1.0 - fluidMask * 0.88) * lerp(0.50, 1.0, macroPatch) * lerp(0.60, 1.0, mediumPatch) * 1.25;

    // 2. Compact moss, heather, and alpine bryophyte/lichen cushions (soil benches, sheltered wet ledges, caprocks).
    const float bareRockWetLedgeGate = smoothstep(0.56, 0.86, upwardFacingCosine);
    const float moistColonyBoost =
        saturate(wetness * 0.36 * bareRockWetLedgeGate + vegetationCover * 0.80) *
        smoothstep(264.0, 275.0, temperatureKelvin) * (1.0 - smoothstep(312.0, 324.0, temperatureKelvin)) *
        (1.0 - snowIceCover) * submergenceGate * exposedBlockWallSuppression;
    const float cushionOrganicWeight =
        max(organicTurfAffinity * 0.82 * reposeSlopeGate, moistColonyBoost * 0.46) *
        lerp(0.45, 1.0, macroPatch) * (0.68 + 0.32 * mediumPatch);

    // 3. Grounded angular scree, talus fragments, stream-bar cobbles, ejecta clasts, and moraine gravel.
    const float screeMatterAffinity = substrateMatterRow.granularClastAffinity;
    const float streamBarPebbleAffinity =
        saturate(max(fluidMask, wetness) * smoothstep(0.52, 0.88, upwardFacingCosine) *
                 (1.0 - smoothstep(0.40, 0.72, waterDepthMeters)));
    const float talusSlopeBand =
        smoothstep(0.18, 0.50, trueSlopeTangent) * (1.0 - smoothstep(1.02, 1.65, trueSlopeTangent));
    const float aridRegolithAffinity =
        (1.0 - vegetationCover) * (1.0 - snowIceCover) * smoothstep(0.40, 0.76, upwardFacingCosine) *
        saturate(0.55 * brittleDamage + 0.45 * debrisCover);
    const float granularClastWeight =
        saturate(max(max(debrisCover * 0.88, screeMatterAffinity),
                     max(streamBarPebbleAffinity * 0.70, max(talusSlopeBand * (0.38 + 0.45 * brittleDamage),
                                                             aridRegolithAffinity)))) *
        (1.0 - snowIceCover * 0.78) * reposeSlopeGate * lerp(0.32, 1.0, finePatch);

    // 4. Low organic litter / needle duff mat OR wind-sculpted snow / firn drift clusters.
    const float snowClusterWeight =
        snowIceCover * smoothstep(0.50, 0.84, upwardFacingCosine) * lerp(0.32, 0.76, macroPatch) *
        lerp(0.42, 1.0, mediumPatch);
    const float litterMatWeight =
        organicTurfAffinity * saturate(soilRetention) * gentleSlopeGate * (1.0 - foliageTuftWeight * 0.50) * 0.36;
    const float surfaceMatWeight = max(snowClusterWeight, litterMatWeight);

    const float totalWeight = foliageTuftWeight + cushionOrganicWeight + granularClastWeight + surfaceMatWeight;
    const float peakPropensity = max(max(foliageTuftWeight, cushionOrganicWeight),
                                     max(granularClastWeight, surfaceMatWeight));
    const float spawnProbability = saturate(peakPropensity * 1.28) * landformStackWeight;
    if (totalWeight <= 1.0e-4 || spawnProbability <= 0.02) {
        return false;
    }

    const float spawnHash = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x13579BDFu);
    if (spawnHash >= spawnProbability) {
        return false;
    }

    const float profileHash = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x2468ACE0u) * totalWeight;
    const float scaleHash = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x369CF258u);
    const float aspectHash = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x48BF1573u);
    const float azimuthHash = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x5AD02791u);
    const float toneHash = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x6BE139A7u);
    const float tiltHashA = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x7CF24BC5u) * 2.0 - 1.0;
    const float tiltHashB = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x8D035DE3u) * 2.0 - 1.0;

    // Measured ring scaling keeps near-field surfels fine and crisp (0.02..0.11 m) while outer Band A rings smoothly
    // grow into compact botanical tussocks & scree clasts (<= 0.34 m) with zero flat pancake artifacts or ring seams.
    const float organicRingScale = ringIndex == 0u ? 1.0 : (ringIndex == 1u ? 1.50 : (ringIndex == 2u ? 2.35 : 3.35));
    const float clastRingScale = ringIndex == 0u ? 1.0 : (ringIndex == 1u ? 1.32 : (ringIndex == 2u ? 1.85 : 2.50));
    const float outerFlattenFactor = ringIndex == 0u ? 1.0 : (ringIndex == 1u ? 0.90 : (ringIndex == 2u ? 0.74 : 0.60));

    float radiusMeters = 0.05;
    float aspectRatio = 0.45;
    uint shapeProfileCode = gpuSurfelShapeProfileCushion;
    bool organicFoliage = false;
    float3 albedoRgb = mantleResult.linearAlbedoRgb;
    float roughness = mantleResult.roughness;
    float complianceOrWetness = wetness;
    float normalEmbedFraction = 0.06;
    float3 orientedChartNormal = surfaceChartNormalUnit;

    const float patchToneScale = lerp(0.86, 1.14, macroPatch) * lerp(0.93, 1.07, mediumPatch) * lerp(0.93, 1.07, toneHash);
    if (profileHash < foliageTuftWeight) {
        const SurfelSubstrateOpticalRow foliageRow = surfelSubstrateOpticalTable[surfelOpticalRowFoliageTuft];
        shapeProfileCode = gpuSurfelShapeProfileFoliageTuft;
        organicFoliage = true;
        radiusMeters = clamp(lerp(0.044, 0.106, scaleHash) * organicRingScale, 0.036, 0.38);
        aspectRatio = clamp(lerp(0.95, 1.68, aspectHash) * outerFlattenFactor, 0.42, 1.72);
        const float3 botanicalDrift =
            lerp(lerp(foliageRow.primaryLinearAlbedoRgb, foliageRow.secondaryLinearAlbedoRgb, macroPatch),
                 foliageRow.tertiaryLinearAlbedoRgb, saturate((1.0 - wetness) * 0.44 * (1.0 - mediumPatch)));
        albedoRgb = lerp(mantleResult.linearAlbedoRgb, botanicalDrift, 0.58) * patchToneScale;
        roughness = lerp(foliageRow.minimumRoughness, foliageRow.maximumRoughness, toneHash);
        complianceOrWetness = lerp(0.55, 1.0, aspectHash);
        normalEmbedFraction = 0.16;
        const float3 upwardGrowthNormal = normalize(lerp(surfaceChartNormalUnit, float3(0.0, 1.0, 0.0), 0.58));
        orientedChartNormal = normalize(upwardGrowthNormal + float3(tiltHashA * 0.46, 0.0, tiltHashB * 0.46));
    } else if (profileHash < foliageTuftWeight + cushionOrganicWeight) {
        const SurfelSubstrateOpticalRow cushionRow = surfelSubstrateOpticalTable[surfelOpticalRowOrganicCushion];
        shapeProfileCode = gpuSurfelShapeProfileCushion;
        organicFoliage = true;
        const float lushBotanicalGate = saturate(vegetationCover * 1.45);
        const float bareRockScale = lerp(0.58, 1.0, lushBotanicalGate);
        radiusMeters = clamp(lerp(0.042, 0.100, scaleHash) * bareRockScale * organicRingScale, 0.024, 0.38);
        aspectRatio = clamp(lerp(0.38, 0.68, aspectHash) * outerFlattenFactor, 0.22, 0.72);
        const float3 mineralBiofilmTint = mantleResult.linearAlbedoRgb * cushionRow.tertiaryLinearAlbedoRgb;
        const float3 cushionPalette = lerp(
            mineralBiofilmTint,
            lerp(cushionRow.secondaryLinearAlbedoRgb, cushionRow.primaryLinearAlbedoRgb,
                 saturate(wetness * 0.55 + macroPatch * 0.45)),
            lushBotanicalGate);
        albedoRgb = lerp(mantleResult.linearAlbedoRgb, cushionPalette, lerp(0.35, 0.58, lushBotanicalGate)) * patchToneScale;
        roughness = lerp(cushionRow.minimumRoughness, cushionRow.maximumRoughness, toneHash);
        complianceOrWetness = lerp(0.10, 0.28, scaleHash) * lushBotanicalGate;
        normalEmbedFraction = 0.08;
        orientedChartNormal = normalize(surfaceChartNormalUnit + float3(tiltHashA * 0.22, 0.0, tiltHashB * 0.22));
    } else if (profileHash < foliageTuftWeight + cushionOrganicWeight + granularClastWeight) {
        shapeProfileCode = gpuSurfelShapeProfileGranularClast;
        organicFoliage = false;
        radiusMeters = clamp(lerp(0.022, 0.088, scaleHash * scaleHash) * clastRingScale, 0.020, 0.28);
        aspectRatio = clamp(lerp(0.34, 0.64, aspectHash) * lerp(1.0, outerFlattenFactor, 0.4), 0.26, 0.66);
        const float3 mineralShift = float3(1.0 + 0.08 * tiltHashA, 1.0 + 0.03 * tiltHashB, 1.0 - 0.07 * tiltHashA);
        albedoRgb = evaluateWetSurfaceAlbedoRgb(
            mantleResult.linearAlbedoRgb * lerp(0.80, 1.20, toneHash) * mineralShift, wetness * 0.45);
        roughness = clamp(mantleResult.roughness + (toneHash - 0.5) * 0.20 - wetness * 0.26, 0.22, 0.95);
        complianceOrWetness = wetness;
        normalEmbedFraction = 0.06;
        orientedChartNormal = normalize(surfaceChartNormalUnit + float3(tiltHashA * 0.28, 0.0, tiltHashB * 0.28));
    } else {
        shapeProfileCode = gpuSurfelShapeProfileSurfaceMat;
        organicFoliage = false;
        radiusMeters = clamp(lerp(0.038, 0.098, scaleHash) * organicRingScale, 0.032, 0.34);
        aspectRatio = clamp(lerp(0.22, 0.42, aspectHash) * outerFlattenFactor, 0.18, 0.44);
        const bool isSnowDriftCluster = snowClusterWeight >= litterMatWeight;
        const SurfelSubstrateOpticalRow matRow = surfelSubstrateOpticalTable[
            isSnowDriftCluster ? surfelOpticalRowCryosphereDrift : surfelOpticalRowOrganicLitter];
        const float matBlendWeight = isSnowDriftCluster ? 0.42 : 0.46;
        const float matToneScale = isSnowDriftCluster ? lerp(0.94, 1.04, toneHash) : patchToneScale;
        albedoRgb = lerp(mantleResult.linearAlbedoRgb, matRow.primaryLinearAlbedoRgb, matBlendWeight) * matToneScale;
        roughness = lerp(matRow.minimumRoughness, matRow.maximumRoughness, toneHash);
        complianceOrWetness = isSnowDriftCluster ? 0.22 : (wetness * 0.60);
        normalEmbedFraction = 0.05;
        orientedChartNormal = normalize(surfaceChartNormalUnit + float3(tiltHashA * 0.14, 0.0, tiltHashB * 0.14));
    }

    // Offset ellipsoid center slightly outward along surface normal so bases anchor cleanly into the SDF with zero float.
    const float heightAxisMeters = radiusMeters * aspectRatio;
    surfelOut.chartPositionMeters = surfaceChartMeters + surfaceChartNormalUnit * (heightAxisMeters * normalEmbedFraction);
    surfelOut.chartNormalUnit = orientedChartNormal;
    surfelOut.radiusMeters = radiusMeters;
    surfelOut.aspectRatio = aspectRatio;
    surfelOut.azimuthRadians = azimuthHash * 6.28318530718;
    surfelOut.shapeProfileCode = shapeProfileCode;
    surfelOut.ringIndex = ringIndex;
    surfelOut.organicFoliage = organicFoliage;
    surfelOut.active = true;
    surfelOut.linearAlbedoRgb = clamp(albedoRgb, float3(0.012, 0.012, 0.012), float3(0.94, 0.94, 0.94));
    surfelOut.roughness = clamp(roughness, gpuSurfelMinimumRoughness, gpuSurfelMaximumRoughness);
    surfelOut.complianceOrWetness = saturate(complianceOrWetness);
    return true;
}
