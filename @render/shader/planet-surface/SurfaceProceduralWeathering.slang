// Unified procedural surface weathering composition applied identically across Band A (SparseSdfTerrain) and
// Band B/C (GpuTerrainMeshlet): Lekner & Dorf (1988) capillary wet shoreline darkening, curvature-driven weathered
// micro-bevel abrasion on convex rock edges and mineral accumulation in concave corners, and subtle gravity-aligned
// anisotropic drainage micro-streaks on steep weathered bedrock faces (zero artificial black ink; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceWeatheringFields.slang"

struct SurfaceProceduralWeatheringResult {
    float3 albedoRgb;
    float roughness;
    float effectiveFilmWetness;
    float wetNormalFlattening;
    float edgeBevelNormalSoftening;
    float3 macroChartHeightGradient;
};

// Rebase-invariant low-frequency spatial modulation for natural Rest Areas (calm weathered faces alternating with
// intricate fractured micro-detail) shared cleanly across Band A and Band B terrain shading.
float evaluateRestAreaDetailActivity(
    float3 materialCoordinatesMeters, uint4 surfaceGrid, float waterContactProximity, float upwardCosine,
    float snowIceCover
) {
    const float cellsPerMeter = float(max(surfaceGrid.z, 1u));
    const float3 voxelCoordinates = materialCoordinatesMeters * cellsPerMeter;
    const float3 voxelFloor = floor(voxelCoordinates);
    const float3 voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedVoxelCell =
        asuint(int3(voxelFloor)) + uint3(surfaceGrid.x, 0x40000000u, surfaceGrid.y) +
        uint3(0x40000000u, 0u, 0x40000000u);
    const float4 broadField = evaluateRebaseInvariantOctaveThreeDimensional(
        biasedVoxelCell, voxelFraction, 1u, 6u, uint3(613u, 1181u, 1747u));
    const float4 secondaryField = evaluateRebaseInvariantOctaveThreeDimensional(
        biasedVoxelCell, voxelFraction, 1u, 5u, uint3(1453u, 823u, 2267u));
    const float normalizedWave = saturate(0.54 + 0.36 * broadField.x + 0.16 * secondaryField.x);
    const float smoothRestActivity = lerp(0.56, 1.34, smoothstep(0.16, 0.84, normalizedWave));
    const float waterWornCalmness = saturate(waterContactProximity) * 0.22 + saturate(upwardCosine) * 0.06;
    const float mineralActivity = clamp(smoothRestActivity * (1.0 - waterWornCalmness), 0.48, 1.34);
    // Keep pure snow/ice sheets strictly independent of underlying bedrock flags while preserving subtle wind variation.
    return lerp(mineralActivity, lerp(0.80, 1.08, normalizedWave), saturate(snowIceCover));
}

SurfaceProceduralWeatheringResult applyProceduralSurfaceWeathering(
    float3 baseAlbedoRgb, float baseRoughness, float baseEffectiveFilmWetness, float baseWetNormalFlattening,
    float existingWetness, float waterContactProximity, float fractureProximity, float combinedMicroHeight,
    float cavityAmbientOcclusion, float combinedIndirectOcclusion, float organicVelvetFraction, float bedrockWeight,
    float snowIceCover, float moltenPlateWeight, float surfaceTemperatureKelvin, float3 materialCoordinatesMeters,
    float stratigraphicHeightMeters, uint4 surfaceGrid, float3 surfaceNormalUnit, float3 radialUpUnit,
    float analyticalScaledCurvature, float horizontalFootprintMeters, float verticalFootprintMeters,
    float4 weatheringAndHazeParameters
) {
    const float nonMoltenMask = 1.0 - saturate(moltenPlateWeight);
    const float exposedRockMask = nonMoltenMask * (1.0 - saturate(snowIceCover));
    const float upwardCosine = saturate(dot(surfaceNormalUnit, radialUpUnit));

    float3 resolvedAlbedoRgb = baseAlbedoRgb;
    float resolvedRoughness = baseRoughness;
    float resolvedFilmWetness = baseEffectiveFilmWetness;
    float resolvedWetNormalFlattening = baseWetNormalFlattening;
    float edgeBevelNormalSoftening = 1.0;
    float3 macroChartHeightGradient = float3(0.0, 0.0, 0.0);

    // 1. Curvature-driven weathered micro-bevel on convex edges & subtle mineral accumulation in concave corners.
    const float clampedCurvature = clamp(analyticalScaledCurvature, -1.0, 1.0);
    const float organicSuppression = 1.0 - 0.72 * saturate(organicVelvetFraction);
    if (exposedRockMask > 1.0e-3 && abs(clampedCurvature) > 0.04) {
        const float convexEdgeMask =
            smoothstep(0.08, 0.72, clampedCurvature) * exposedRockMask * (0.28 + 0.72 * bedrockWeight) *
            organicSuppression;
        if (convexEdgeMask > 1.0e-3) {
            const float3 abrasionLift = lerp(float3(1.0, 1.0, 1.0), float3(1.13, 1.11, 1.08), convexEdgeMask);
            resolvedAlbedoRgb *= abrasionLift;
            const float bevelRoughnessFloor = resolvedRoughness >= 0.78 ? 0.78 : 0.30;
            resolvedRoughness =
                lerp(resolvedRoughness, max(resolvedRoughness - 0.025, bevelRoughnessFloor), convexEdgeMask * 0.50);
            edgeBevelNormalSoftening = lerp(1.0, 0.76, convexEdgeMask);
        }

        const float concaveCornerMask =
            smoothstep(0.08, 0.75, -clampedCurvature) * exposedRockMask * (0.45 + 0.55 * (1.0 - cavityAmbientOcclusion));
        if (concaveCornerMask > 1.0e-3) {
            const float3 accumulationTint = lerp(float3(1.0, 1.0, 1.0), float3(0.84, 0.83, 0.81), concaveCornerMask);
            resolvedAlbedoRgb *= accumulationTint;
            resolvedRoughness = lerp(resolvedRoughness, min(resolvedRoughness + 0.035, 0.96),
                                     concaveCornerMask * (1.0 - saturate(existingWetness)));
        }
    }

    // 2. Subtle gravity-aligned anisotropic water-drainage micro-streaks on steep weathered bedrock faces.
    const float steepWallMask = 1.0 - smoothstep(0.32, 0.76, upwardCosine);
    const float wallFootprintMeters = max(min(horizontalFootprintMeters, verticalFootprintMeters), 1.0e-3);
    const float drainageNyquistWeight = evaluateNyquistAttenuationWeight(1.15, wallFootprintMeters);
    const float drainageEligibility =
        steepWallMask * exposedRockMask * bedrockWeight * organicSuppression * drainageNyquistWeight;
    if (drainageEligibility > 0.02) {
        const float cellsPerMeter = float(max(surfaceGrid.z, 1u));
        const float3 stretchedCoordinates =
            float3(materialCoordinatesMeters.x * 1.65, materialCoordinatesMeters.y * 0.34,
                   materialCoordinatesMeters.z * 1.65) *
            cellsPerMeter;
        const float3 streakFloor = floor(stretchedCoordinates);
        const float3 streakFraction = stretchedCoordinates - streakFloor;
        const uint3 streakCell = asuint(int3(streakFloor)) + uint3(surfaceGrid.x, 0x40000000u, surfaceGrid.y) +
                                 uint3(0x40000000u, 0u, 0x40000000u);
        const float4 streakNoise = evaluateRebaseInvariantOctaveThreeDimensional(
            streakCell, streakFraction, 1u, 3u, uint3(887u, 1511u, 2129u));
        const float climaticMoisture = saturate(weatheringAndHazeParameters.x);
        const float drainageActivity =
            drainageEligibility * (0.35 + 0.40 * climaticMoisture + 0.25 * saturate(waterContactProximity));
        const float streakChannel = smoothstep(0.08, 0.72, streakNoise.x) * drainageActivity;
        resolvedAlbedoRgb *= lerp(float3(1.0, 1.0, 1.0), float3(0.93, 0.94, 0.96), streakChannel);
        const float streakRoughnessFloor = existingWetness > 0.28 ? 0.28 : (resolvedRoughness >= 0.78 ? 0.78 : 0.32);
        resolvedRoughness =
            lerp(resolvedRoughness, max(resolvedRoughness - 0.035, streakRoughnessFloor), streakChannel * 0.65);
    }

    // 2b. Rebase-invariant Nyquist-gated macro landscape tonal, roughness, & subtle micro-topography breakup
    // (16 m, 32 m, and 128 m physical wavelengths at 4 cells/m, locked dynamically to surfaceGrid.z) activating smoothly
    // at mid-to-far footprints (> ~35 m) across Band A/B/C so distant valleys show organic breakup without flat quads.
    const float macroFootprintMeters = wallFootprintMeters;
    const float macroRangeActivation =
        smoothstep(lerp(0.075, 0.014, saturate(organicVelvetFraction)),
                   lerp(0.20, 0.085, saturate(organicVelvetFraction)), macroFootprintMeters) *
        exposedRockMask;
    const float cellsPerMeter = float(max(surfaceGrid.z, 1u));
    const float fineLandscapeWavelengthMeters = float(1u << 6u) / cellsPerMeter;
    const float mesoLandscapeWavelengthMeters = float(1u << 7u) / cellsPerMeter;
    const float broadLandscapeWavelengthMeters = float(1u << 9u) / cellsPerMeter;
    const float fineLandscapeNyquist =
        evaluateNyquistAttenuationWeight(fineLandscapeWavelengthMeters, macroFootprintMeters);
    const float mesoLandscapeNyquist =
        evaluateNyquistAttenuationWeight(mesoLandscapeWavelengthMeters, macroFootprintMeters);
    const float broadLandscapeNyquist =
        evaluateNyquistAttenuationWeight(broadLandscapeWavelengthMeters, macroFootprintMeters);
    if (macroRangeActivation > 1.0e-3 &&
        (fineLandscapeNyquist > 1.0e-3 || mesoLandscapeNyquist > 1.0e-3 || broadLandscapeNyquist > 1.0e-3)) {
        const float3 voxelCoordinates = materialCoordinatesMeters * cellsPerMeter;
        const float3 voxelFloor = floor(voxelCoordinates);
        const float3 voxelFraction = voxelCoordinates - voxelFloor;
        const uint3 biasedVoxelCell =
            asuint(int3(voxelFloor)) + uint3(surfaceGrid.x, 0x40000000u, surfaceGrid.y) +
            uint3(0x40000000u, 0u, 0x40000000u);
        float combinedWave = 0.0;
        float warmthWave = 0.0;
        float3 slopeGradientAccumulation = float3(0.0, 0.0, 0.0);
        if (fineLandscapeNyquist > 1.0e-3) {
            const float4 fineField = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 1u, 6u, uint3(293u, 733u, 1289u));
            combinedWave += fineField.x * (0.42 * fineLandscapeNyquist);
            warmthWave += fineField.x * (0.50 * fineLandscapeNyquist);
            slopeGradientAccumulation += fineField.yzw * (0.95 * fineLandscapeNyquist);
        }
        if (mesoLandscapeNyquist > 1.0e-3) {
            const float4 mesoField = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 1u, 7u, uint3(431u, 947u, 1597u));
            combinedWave += mesoField.x * (0.48 * mesoLandscapeNyquist);
            warmthWave += mesoField.x * (0.55 * mesoLandscapeNyquist);
            slopeGradientAccumulation += mesoField.yzw * (1.80 * mesoLandscapeNyquist);
        }
        if (broadLandscapeNyquist > 1.0e-3) {
            const float4 broadField = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 1u, 9u, uint3(1091u, 1871u, 2713u));
            combinedWave += broadField.x * (0.46 * broadLandscapeNyquist);
            warmthWave -= broadField.x * (0.45 * broadLandscapeNyquist);
            slopeGradientAccumulation += broadField.yzw * (4.80 * broadLandscapeNyquist);
        }
        const float surficialPatchMask = (1.0 - bedrockWeight) * (1.0 - saturate(snowIceCover));
        const float organicAndSoilWeight = saturate(surficialPatchMask * (0.55 + 0.45 * saturate(organicVelvetFraction)));
        const float upwardSlopeEligibility = smoothstep(0.25, 0.72, upwardCosine);
        const float luminanceAmplitude =
            lerp(0.04, 0.16, organicAndSoilWeight) * (0.30 + 0.70 * upwardSlopeEligibility) *
            (1.0 - 0.55 * saturate(snowIceCover)) * macroRangeActivation;
        const float luminanceScale = clamp(1.0 + combinedWave * luminanceAmplitude, 0.80, 1.20);
        const float3 dryWarmTint =
            lerp(float3(0.93, 0.99, 1.05), float3(1.10, 1.03, 0.89), saturate(0.5 + 0.5 * warmthWave));
        const float tintStrength =
            organicAndSoilWeight * (0.62 + 0.32 * saturate(weatheringAndHazeParameters.y)) * macroRangeActivation;
        resolvedAlbedoRgb *= luminanceScale * lerp(float3(1.0, 1.0, 1.0), dryWarmTint, tintStrength);
        const float dryRoughnessModulation =
            combinedWave * (0.055 * exposedRockMask * (1.0 - saturate(resolvedFilmWetness)) * macroRangeActivation);
        const float macroRoughnessFloor = resolvedRoughness >= 0.78 ? 0.78 : 0.10;
        resolvedRoughness = clamp(resolvedRoughness - dryRoughnessModulation, macroRoughnessFloor, 0.97);
        const float normalUndulationGain =
            lerp(0.12, 0.65, organicAndSoilWeight) * upwardSlopeEligibility * macroRangeActivation *
            resolvedWetNormalFlattening;
        macroChartHeightGradient = slopeGradientAccumulation * normalUndulationGain;
    }

    // 3. Physically based capillary wet contact band (~0.4..1.8 m above local liquid water) via Lekner & Dorf (1988).
    const float clampedProximity = saturate(waterContactProximity);
    if (clampedProximity > 0.02 && surfaceTemperatureKelvin >= 272.5 && exposedRockMask > 1.0e-3) {
        const float heightAboveWaterMeters = (1.0 - clampedProximity) * 6.0;
        const float capillaryRiseMeters = lerp(1.24, 1.85, upwardCosine) + combinedMicroHeight * 0.26;
        const float capillaryBandWeight =
            (1.0 - smoothstep(0.18, max(capillaryRiseMeters, 0.48), heightAboveWaterMeters)) *
            smoothstep(0.02, 0.10, clampedProximity) * exposedRockMask;
        if (capillaryBandWeight > 1.0e-3) {
            // Exact Lekner & Dorf (1988) Eqs. 2-4 (n = 1.333, R_l = 0.02037, p = 0.471): rich saturated wet darkening.
            const float3 leknerDorfWetAlbedoRgb =
                (resolvedAlbedoRgb * (0.97963 * 0.529)) /
                max(float3(1.0, 1.0, 1.0) - 0.471 * resolvedAlbedoRgb, float3(0.25, 0.25, 0.25));
            const float additionalDarkeningWeight =
                saturate(capillaryBandWeight - existingWetness * 0.55) * (1.0 - 0.30 * organicVelvetFraction);
            resolvedAlbedoRgb = lerp(resolvedAlbedoRgb, leknerDorfWetAlbedoRgb, additionalDarkeningWeight);

            const float nonOrganicWeight = 1.0 - 0.85 * organicVelvetFraction;
            const float capillaryTargetRoughness = lerp(0.21, 0.12, smoothstep(0.32, 0.94, capillaryBandWeight));
            resolvedRoughness = min(
                resolvedRoughness, lerp(resolvedRoughness, capillaryTargetRoughness, capillaryBandWeight * nonOrganicWeight));
            resolvedFilmWetness = max(resolvedFilmWetness, capillaryBandWeight * 0.96 * nonOrganicWeight);
            resolvedWetNormalFlattening = min(resolvedWetNormalFlattening, 1.0 - 0.52 * capillaryBandWeight);
        }
    }

    SurfaceProceduralWeatheringResult result;
    result.albedoRgb = clamp(resolvedAlbedoRgb, float3(0.0015), float3(0.98));
    result.roughness = clamp(resolvedRoughness, 0.10, 0.97);
    result.effectiveFilmWetness = saturate(resolvedFilmWetness);
    result.wetNormalFlattening = clamp(resolvedWetNormalFlattening, 0.25, 1.0);
    result.edgeBevelNormalSoftening = clamp(edgeBevelNormalSoftening, 0.65, 1.0);
    result.macroChartHeightGradient = macroChartHeightGradient;
    return result;
}
