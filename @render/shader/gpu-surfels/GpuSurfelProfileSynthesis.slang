// 3D GPU Surfel optical & geometric profile synthesis helper (<= 250 lines): resolves ellipsoid dimensions, albedo,
// roughness, normal orientation, and SDF root embedding across foliage tuft, organic cushion, granular clast, and
// surface mat profiles strictly from data-driven SurficialMantleResult rows.
#pragma once

#include "gpu-surfels/GpuSurfelShared.slang"
#include "sparse-sdf/VolumeStackMantle.slang"

float evaluateSurfelHashUnitFloat(uint seedWord) {
    return float(hashSparseSdfInteger(seedWord) & 0x00FFFFFFu) * (1.0 / 16777215.0);
}

void finalizeSynthesizedGpuSurfel(float3 surfaceChartMeters, float3 surfaceChartNormalUnit, uint ringIndex,
                                  uint deterministicCellSeed, SurficialMantleResult mantleResult, float vegetationCover,
                                  float wetness, float macroPatch, float mediumPatch, float foliageTuftWeight,
                                  float cushionOrganicWeight, float granularClastWeight, float snowClusterWeight,
                                  float litterMatWeight, float totalWeight, out UnpackedGpuSurfel surfelOut) {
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

    const float patchToneScale =
        lerp(0.86, 1.14, macroPatch) * lerp(0.93, 1.07, mediumPatch) * lerp(0.93, 1.07, toneHash);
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
    surfelOut.linearAlbedoRgb = clamp(albedoRgb, float3(0.008, 0.008, 0.008), float3(0.96, 0.96, 0.96));
    surfelOut.roughness = clamp(roughness, 0.14, 0.98);
    surfelOut.complianceOrWetness = saturate(complianceOrWetness);
}
