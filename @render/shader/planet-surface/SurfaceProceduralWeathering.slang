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
    const float normalizedWave = saturate(0.54 + 0.44 * broadField.x);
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
    const half nonMoltenMask = half(1.0h) - half(saturate(moltenPlateWeight));
    const half exposedRockMask = nonMoltenMask * (half(1.0h) - half(saturate(snowIceCover)));
    const half upwardCosine = half(saturate(dot(surfaceNormalUnit, radialUpUnit)));

    half3 resolvedAlbedoRgb = half3(saturate(baseAlbedoRgb));
    half resolvedRoughness = half(clamp(baseRoughness, 0.08, 0.98));
    half resolvedFilmWetness = half(saturate(baseEffectiveFilmWetness));
    half resolvedWetNormalFlattening = half(clamp(baseWetNormalFlattening, 0.25, 1.0));
    half edgeBevelNormalSoftening = half(1.0h);
    float3 macroChartHeightGradient = float3(0.0, 0.0, 0.0);

    // 1. Curvature-driven weathered micro-bevel on convex edges & subtle mineral accumulation in concave corners.
    const half clampedCurvature = half(clamp(analyticalScaledCurvature, -1.0, 1.0));
    const half organicVelvetHalf = half(saturate(organicVelvetFraction));
    const half bedrockWeightHalf = half(saturate(bedrockWeight));
    const half existingWetnessHalf = half(saturate(existingWetness));
    const half organicSuppression = half(1.0h) - half(0.72h) * organicVelvetHalf;
    if (exposedRockMask > half(1.0e-3h) && abs(clampedCurvature) > half(0.04h)) {
        const half convexEdgeMask =
            smoothstep(half(0.08h), half(0.72h), clampedCurvature) * exposedRockMask *
            (half(0.28h) + half(0.72h) * bedrockWeightHalf) * organicSuppression;
        if (convexEdgeMask > half(1.0e-3h)) {
            const half3 abrasionLift = lerp(half3(1.0h, 1.0h, 1.0h), half3(1.13h, 1.11h, 1.08h), convexEdgeMask);
            resolvedAlbedoRgb *= abrasionLift;
            const half bevelRoughnessFloor = resolvedRoughness >= half(0.78h) ? half(0.78h) : half(0.30h);
            resolvedRoughness = lerp(
                resolvedRoughness, max(resolvedRoughness - half(0.025h), bevelRoughnessFloor),
                convexEdgeMask * half(0.50h));
            edgeBevelNormalSoftening = lerp(half(1.0h), half(0.76h), convexEdgeMask);
        }

        const half concaveCornerMask =
            smoothstep(half(0.08h), half(0.75h), -clampedCurvature) * exposedRockMask *
            (half(0.45h) + half(0.55h) * (half(1.0h) - half(saturate(cavityAmbientOcclusion))));
        if (concaveCornerMask > half(1.0e-3h)) {
            const half3 accumulationTint = lerp(half3(1.0h, 1.0h, 1.0h), half3(0.84h, 0.83h, 0.81h), concaveCornerMask);
            resolvedAlbedoRgb *= accumulationTint;
            resolvedRoughness = lerp(resolvedRoughness, min(resolvedRoughness + half(0.035h), half(0.96h)),
                                     concaveCornerMask * (half(1.0h) - existingWetnessHalf));
        }
    }

    // 2. Subtle gravity-aligned anisotropic water-drainage micro-streaks on steep weathered bedrock faces.
    const half steepWallMask = half(1.0h) - smoothstep(half(0.32h), half(0.76h), upwardCosine);
    const float wallFootprintMeters = max(min(horizontalFootprintMeters, verticalFootprintMeters), 1.0e-3);
    const half drainageNyquistWeight = half(evaluateNyquistAttenuationWeight(1.15, wallFootprintMeters));
    const half drainageEligibility =
        steepWallMask * exposedRockMask * bedrockWeightHalf * organicSuppression * drainageNyquistWeight;
    if (drainageEligibility > half(0.02h)) {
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
        const half climaticMoisture = half(saturate(weatheringAndHazeParameters.x));
        const half drainageActivity = drainageEligibility *
            (half(0.35h) + half(0.40h) * climaticMoisture + half(0.25h) * half(saturate(waterContactProximity)));
        const half streakChannel = smoothstep(half(0.08h), half(0.72h), half(streakNoise.x)) * drainageActivity;
        resolvedAlbedoRgb *= lerp(half3(1.0h, 1.0h, 1.0h), half3(0.93h, 0.94h, 0.96h), streakChannel);
        const half streakRoughnessFloor =
            existingWetnessHalf > half(0.28h)
                ? half(0.28h)
                : (resolvedRoughness >= half(0.78h) ? half(0.78h) : half(0.32h));
        resolvedRoughness = lerp(
            resolvedRoughness, max(resolvedRoughness - half(0.035h), streakRoughnessFloor),
            streakChannel * half(0.65h));
    }

    // 2b. Rebase-invariant Nyquist-gated macro landscape tonal, roughness, & subtle micro-topography breakup
    // (16 m, 32 m, and 128 m physical wavelengths at 4 cells/m, locked dynamically to surfaceGrid.z) activating smoothly
    // at mid-to-far footprints (> ~35 m) across Band A/B/C so distant valleys show organic breakup without flat quads.
    const float macroFootprintMeters = wallFootprintMeters;
    const half macroRangeActivation = half(
        smoothstep(lerp(0.075, 0.014, float(organicVelvetHalf)),
                   lerp(0.20, 0.085, float(organicVelvetHalf)), macroFootprintMeters)) *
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
    if (macroRangeActivation > half(1.0e-3h) &&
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
        if (fineLandscapeNyquist > 0.05) {
            const float4 fineField = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 1u, 6u, uint3(293u, 733u, 1289u));
            combinedWave += fineField.x * (0.42 * fineLandscapeNyquist);
            warmthWave += fineField.x * (0.50 * fineLandscapeNyquist);
            slopeGradientAccumulation += fineField.yzw * (0.95 * fineLandscapeNyquist);
        }
        if (mesoLandscapeNyquist > 0.05) {
            const float4 mesoField = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 1u, 7u, uint3(431u, 947u, 1597u));
            combinedWave += mesoField.x * (0.48 * mesoLandscapeNyquist);
            warmthWave += mesoField.x * (0.55 * mesoLandscapeNyquist);
            slopeGradientAccumulation += mesoField.yzw * (1.80 * mesoLandscapeNyquist);
        }
        if (broadLandscapeNyquist > 0.05 && fineLandscapeNyquist <= 0.35) {
            const float4 broadField = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 1u, 9u, uint3(1091u, 1871u, 2713u));
            combinedWave += broadField.x * (0.46 * broadLandscapeNyquist);
            warmthWave -= broadField.x * (0.45 * broadLandscapeNyquist);
            slopeGradientAccumulation += broadField.yzw * (4.80 * broadLandscapeNyquist);
        }
        const half snowIceCoverHalf = half(saturate(snowIceCover));
        const half surficialPatchMask = (half(1.0h) - bedrockWeightHalf) * (half(1.0h) - snowIceCoverHalf);
        const half organicAndSoilWeight = saturate(surficialPatchMask * (half(0.55h) + half(0.45h) * organicVelvetHalf));
        const half upwardSlopeEligibility = smoothstep(half(0.25h), half(0.72h), upwardCosine);
        const half luminanceAmplitude =
            lerp(half(0.04h), half(0.16h), organicAndSoilWeight) * (half(0.30h) + half(0.70h) * upwardSlopeEligibility) *
            (half(1.0h) - half(0.55h) * snowIceCoverHalf) * macroRangeActivation;
        const half combinedWaveHalf = half(clamp(combinedWave, -4.0, 4.0));
        const half luminanceScale = clamp(half(1.0h) + combinedWaveHalf * luminanceAmplitude, half(0.80h), half(1.20h));
        const half3 dryWarmTint = lerp(
            half3(0.93h, 0.99h, 1.05h), half3(1.10h, 1.03h, 0.89h),
            saturate(half(0.5h) + half(0.5h) * half(clamp(warmthWave, -4.0, 4.0))));
        const half tintStrength = organicAndSoilWeight *
            (half(0.62h) + half(0.32h) * half(saturate(weatheringAndHazeParameters.y))) * macroRangeActivation;
        resolvedAlbedoRgb *= luminanceScale * lerp(half3(1.0h, 1.0h, 1.0h), dryWarmTint, tintStrength);
        const half dryRoughnessModulation = combinedWaveHalf *
            (half(0.055h) * exposedRockMask * (half(1.0h) - saturate(resolvedFilmWetness)) * macroRangeActivation);
        const half macroRoughnessFloor = resolvedRoughness >= half(0.78h) ? half(0.78h) : half(0.10h);
        resolvedRoughness = clamp(resolvedRoughness - dryRoughnessModulation, macroRoughnessFloor, half(0.97h));
        const float normalUndulationGain =
            float(lerp(half(0.12h), half(0.65h), organicAndSoilWeight) * upwardSlopeEligibility * macroRangeActivation *
                  resolvedWetNormalFlattening);
        macroChartHeightGradient = slopeGradientAccumulation * normalUndulationGain;
    }

    // 3. Physically based capillary wet contact band (~0.4..1.8 m above local liquid fluid) via Lekner & Dorf (1988).
    // Liquid vs. frozen phase gating is carried by data-driven waterContactProximity & exposedRockMask (zero K cutoff).
    const half clampedProximity = half(saturate(waterContactProximity));
    if (clampedProximity > half(0.02h) && exposedRockMask > half(1.0e-3h)) {
        const half heightAboveWaterMeters = (half(1.0h) - clampedProximity) * half(6.0h);
        const half capillaryRiseMeters =
            lerp(half(1.24h), half(1.85h), upwardCosine) + half(clamp(combinedMicroHeight, -1.0, 1.0)) * half(0.26h);
        const half capillaryBandWeight =
            (half(1.0h) - smoothstep(half(0.18h), max(capillaryRiseMeters, half(0.48h)), heightAboveWaterMeters)) *
            smoothstep(half(0.02h), half(0.10h), clampedProximity) * exposedRockMask;
        if (capillaryBandWeight > half(1.0e-3h)) {
            // Exact Lekner & Dorf (1988) Eqs. 2-4 (n = 1.333, R_l = 0.02037, p = 0.471): rich saturated wet darkening.
            const half3 leknerDorfWetAlbedoRgb =
                (resolvedAlbedoRgb * half(0.97963 * 0.529)) /
                max(half3(1.0h, 1.0h, 1.0h) - half(0.471h) * resolvedAlbedoRgb, half3(0.25h, 0.25h, 0.25h));
            const half additionalDarkeningWeight =
                saturate(capillaryBandWeight - existingWetnessHalf * half(0.55h)) *
                (half(1.0h) - half(0.30h) * organicVelvetHalf);
            resolvedAlbedoRgb = lerp(resolvedAlbedoRgb, leknerDorfWetAlbedoRgb, additionalDarkeningWeight);

            const half nonOrganicWeight = half(1.0h) - half(0.85h) * organicVelvetHalf;
            const half capillaryTargetRoughness =
                lerp(half(0.21h), half(0.12h), smoothstep(half(0.32h), half(0.94h), capillaryBandWeight));
            resolvedRoughness = min(
                resolvedRoughness,
                lerp(resolvedRoughness, capillaryTargetRoughness, capillaryBandWeight * nonOrganicWeight));
            resolvedFilmWetness = max(resolvedFilmWetness, capillaryBandWeight * half(0.96h) * nonOrganicWeight);
            resolvedWetNormalFlattening =
                min(resolvedWetNormalFlattening, half(1.0h) - half(0.52h) * capillaryBandWeight);
        }
    }

    SurfaceProceduralWeatheringResult result;
    result.albedoRgb = float3(clamp(resolvedAlbedoRgb, half3(0.0015h, 0.0015h, 0.0015h), half3(0.98h, 0.98h, 0.98h)));
    result.roughness = float(clamp(resolvedRoughness, half(0.10h), half(0.97h)));
    result.effectiveFilmWetness = float(saturate(resolvedFilmWetness));
    result.wetNormalFlattening = float(clamp(resolvedWetNormalFlattening, half(0.25h), half(1.0h)));
    result.edgeBevelNormalSoftening = float(clamp(edgeBevelNormalSoftening, half(0.65h), half(1.0h)));
    result.macroChartHeightGradient = macroChartHeightGradient;
    return result;
}
