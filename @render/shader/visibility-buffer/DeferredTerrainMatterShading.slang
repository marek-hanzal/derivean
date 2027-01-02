// Cohesive deferred solid-matter terrain PBR shading helper (480 lines): 1-fetch-per-atlas Sparse Virtual Terrain
// Texturing (Barrett 2008; van Waveren 2009) stacked with compile-time specialized 32x32 TBDR SIMD-classified
// horizontal-plane, single/dual-material, dry/wet, and streaming-triplanar low-VGPR fast-tile paths, plus shared
// cached/analytical terrain shading reused by @catalog/shader/CatalogTurntableShade.frag.slang.
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "virtual-terrain-texturing/EvaluateVirtualTerrainMaterialCore.slang"
#include "visibility-buffer/DeferredBandBReliefPom.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "visibility-buffer/WaveTileClassificationCommon.slang"
#ifdef DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING
#include "virtual-terrain-texturing/SampleVirtualTerrainTexture.slang"
#endif

struct DeferredTerrainSurfaceState {
    VolumetricMatterShadingResult matterShading;
    float bakedVolumetricOcclusion;
    float surfaceTemperatureKelvin;
};

VolumetricMatterShadingResult blendTerrainMatterShadingResults(
    VolumetricMatterShadingResult analyticResult, VolumetricMatterShadingResult cachedResult, float cachedWeight
) {
    VolumetricMatterShadingResult blended;
    blended.albedoRgb = lerp(analyticResult.albedoRgb, cachedResult.albedoRgb, cachedWeight);
    blended.perturbedNormalUnit =
        normalize(lerp(analyticResult.perturbedNormalUnit, cachedResult.perturbedNormalUnit, cachedWeight));
    blended.resolvedOpticalChannels =
        lerp(analyticResult.resolvedOpticalChannels, cachedResult.resolvedOpticalChannels, cachedWeight);
    blended.unresolvedNormalVariance =
        lerp(analyticResult.unresolvedNormalVariance, cachedResult.unresolvedNormalVariance, cachedWeight);
    blended.snowCrystalSparkle = lerp(analyticResult.snowCrystalSparkle, cachedResult.snowCrystalSparkle, cachedWeight);
    blended.cavityAmbientOcclusion =
        lerp(analyticResult.cavityAmbientOcclusion, cachedResult.cavityAmbientOcclusion, cachedWeight);
    blended.directHeightMicroShadow =
        lerp(analyticResult.directHeightMicroShadow, cachedResult.directHeightMicroShadow, cachedWeight);
    blended.vegetationVelvetWeight =
        lerp(analyticResult.vegetationVelvetWeight, cachedResult.vegetationVelvetWeight, cachedWeight);
    blended.metallic = lerp(analyticResult.metallic, cachedResult.metallic, cachedWeight);
    return blended;
}

VolumetricMatterShadingResult finalizeDeferredTerrainMatterFromCore(
    BakedProceduralTerrainMaterialCore materialCore, float3 materialCoordinatesMeters, float3 surfaceNormalUnit,
    float3 radialUpUnit, float3 eastTangentUnit, float3 southTangentUnit, float3 surfaceNormalChartUnit,
    float3 sunDirectionChartUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float eyeDistanceMeters,
    float isotropicFootprintMeters, float surfaceTemperatureKelvin, float moltenPlateWeight, uint4 surfaceGrid,
    bool evaluateMicroGlint
) {
    float3 perturbedNormalUnit = surfaceNormalUnit;
    float grazingNormalVariance = 0.0;
    applyGrazingAntialiasedNormalPerturbation(
        materialCore.combinedChartHeightGradient, eastTangentUnit, radialUpUnit, southTangentUnit, surfaceNormalUnit,
        viewDirectionUnit, sunDirectionUnit, materialCore.wetNormalFlattening, isotropicFootprintMeters,
        perturbedNormalUnit, grazingNormalVariance);

    const float sunCosineOverSurface = saturate(dot(surfaceNormalChartUnit, sunDirectionChartUnit));
    const float grazingSunFactor =
        (1.0 - smoothstep(0.08, 0.62, sunCosineOverSurface)) * smoothstep(0.01, 0.08, sunCosineOverSurface);
    const float microOccludedFraction =
        saturate(dot(materialCore.rawChartHeightGradient, sunDirectionChartUnit) * 0.30 +
                 saturate(0.5 - materialCore.microHeight) * 0.55) *
        grazingSunFactor * saturate(materialCore.reliefAmplitude) * saturate(materialCore.restAreaDetailActivity);
    const float directHeightMicroShadow = clamp(1.0 - 0.22 * microOccludedFraction, 0.84, 1.0);
    const float physicalMicroGlint = evaluateMicroGlint
        ? evaluatePhysicalSurfaceMicroGlint(
              materialCoordinatesMeters, surfaceGrid, perturbedNormalUnit, eastTangentUnit, radialUpUnit,
              southTangentUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, isotropicFootprintMeters,
              max(materialCore.snowIceCover, materialCore.crystalSparkleStrength * 0.45),
              materialCore.effectiveFilmWetness, materialCore.vegetationVelvetWeight, surfaceTemperatureKelvin,
              moltenPlateWeight)
        : 0.0;

    VolumetricMatterShadingResult result;
    result.albedoRgb = materialCore.linearAlbedoRgb;
    result.perturbedNormalUnit = perturbedNormalUnit;
    result.resolvedOpticalChannels = float4(
        materialCore.perceptualRoughness, materialCore.effectiveFilmWetness, materialCore.bedrockWeight,
        materialCore.snowIceCover);
    result.unresolvedNormalVariance = grazingNormalVariance;
    result.snowCrystalSparkle = physicalMicroGlint;
    result.cavityAmbientOcclusion = materialCore.resolvedCavityAmbientOcclusion;
    result.directHeightMicroShadow = directHeightMicroShadow;
    result.vegetationVelvetWeight = materialCore.vegetationVelvetWeight;
    result.metallic = materialCore.metallic;
    return result;
}

#ifdef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
void unpackFastTileTerrainSampleMetrics(
    ResolvedSurfaceSample sample, float3 materialCoordinatesMeters, float3 surfaceNormalUnit, float3 radialUpUnit,
    out float horizontalFootprintMetersOut, out float verticalFootprintMetersOut,
    out float isotropicFootprintMetersOut, out float stratigraphicHeightMetersOut,
    out float stratigraphicDipExposureOut, out float fractureProximityOut, out float analyticalScaledCurvatureOut
) {
    const float2 horizontalAndVerticalFootprint = unpackHalf2Words(sample.word1.x);
    const float2 stratigraphicOffsetAndCurvature = unpackHalf2Words(sample.word1.y);
    const float normalUpAbs = max(abs(dot(surfaceNormalUnit, radialUpUnit)), 0.18);
    const float normalHorizontalAbs = max(sqrt(max(1.0 - normalUpAbs * normalUpAbs, 0.0)), 0.18);
    horizontalFootprintMetersOut = max(horizontalAndVerticalFootprint.x, 1.0e-3);
    verticalFootprintMetersOut = max(horizontalAndVerticalFootprint.y, 1.0e-3);
    isotropicFootprintMetersOut = clamp(
        horizontalAndVerticalFootprint.x < 63.5
            ? (horizontalAndVerticalFootprint.x * normalUpAbs)
            : (horizontalAndVerticalFootprint.y * normalHorizontalAbs),
        1.0e-3, 64.0);
    stratigraphicHeightMetersOut = materialCoordinatesMeters.y + stratigraphicOffsetAndCurvature.x;
    stratigraphicDipExposureOut = float((sample.word1.w >> 24u) & 0xFFu) * (1.0 / 255.0);
    fractureProximityOut = float((sample.word0.w >> 16u) & 0xFFu) * (1.0 / 255.0);
    analyticalScaledCurvatureOut = stratigraphicOffsetAndCurvature.y;
}

// Compile-time specialized low-VGPR cached PBR evaluator for 32x32 TBDR classified daylight terrain bins.
VolumetricMatterShadingResult evaluateFastDaylightTileCachedTerrainShading(
    uint tileUniformPrimaryClass, uint tileUniformSecondaryClass, bool tileHasCurvature,
    float3 materialCoordinatesMeters, float3 linearAlbedoRgb, float bakedVolumetricOcclusion, float inputRoughness,
    float inputWetness, float inputWaterContactProximity, float surfaceTemperatureKelvin,
    float horizontalFootprintMeters, float verticalFootprintMeters, float isotropicFootprintMeters,
    float stratigraphicHeightMeters, float stratigraphicDipExposure, float fractureProximity,
    float analyticalScaledCurvature, uint primaryMatterClass, uint secondaryMatterClass, float secondaryMatterBlend,
    float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, float ambientOcclusion, uint4 surfaceGrid, float4 weatheringAndHazeParameters
) {
    const uint clampedPrimaryClass = (tileUniformPrimaryClass < surfaceMatterClassCount)
        ? tileUniformPrimaryClass
        : min(primaryMatterClass, proceduralPbrMatterClassCount - 1u);
#ifdef DERIVEAN_DEFERRED_TILE_DUAL_MATERIAL
    const uint clampedSecondaryClass = (tileUniformSecondaryClass < surfaceMatterClassCount &&
                                        secondaryMatterBlend > 0.035 &&
                                        min(secondaryMatterClass, proceduralPbrMatterClassCount - 1u) !=
                                            clampedPrimaryClass)
        ? tileUniformSecondaryClass
        : min(secondaryMatterClass, proceduralPbrMatterClassCount - 1u);
#else
    const uint clampedSecondaryClass = clampedPrimaryClass;
#endif
    const float4 primarySlotMetadata = proceduralPbrCacheUniforms.matterClassSlotAndScale[clampedPrimaryClass];
    const float4 primaryOpticsMetadata = proceduralPbrCacheUniforms.matterClassOpticalModulation[clampedPrimaryClass];
    const float4 primaryTintMetadata =
        proceduralPbrCacheUniforms.matterClassMineralogyReferenceTint[clampedPrimaryClass];
    const float4 primarySamplingControls = proceduralPbrCacheUniforms.matterClassSamplingControls[clampedPrimaryClass];
    const SurfaceMatterOpticalRow primaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedPrimaryClass);
#ifdef DERIVEAN_DEFERRED_TILE_DUAL_MATERIAL
    const SurfaceMatterOpticalRow secondaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedSecondaryClass);
#else
    const SurfaceMatterOpticalRow secondaryOpticalRow = primaryOpticalRow;
#endif

    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = cross(eastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, southTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, eastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, southTangentUnit));
    const float rawUpwardCosine = surfaceNormalChartUnit.y;
    const float grazingAnisotropyScale = 1.0 / clamp(abs(dot(surfaceNormalUnit, viewDirectionUnit)), 0.25, 1.0);

#ifdef DERIVEAN_DEFERRED_TILE_FULL_TRIPLANAR
    const TriplanarProceduralPbrSample primarySample = sampleStreamingCachedProceduralPbrTriplanar(
        proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray, primarySlotMetadata.x,
        primarySlotMetadata.y, primarySlotMetadata.w, primaryOpticsMetadata.x, primaryTintMetadata.rgb,
        primarySamplingControls, materialCoordinatesMeters, stratigraphicHeightMeters, stratigraphicDipExposure,
        surfaceNormalChartUnit, horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters,
        grazingAnisotropyScale, true);
#else
    const TriplanarProceduralPbrSample primarySample = sampleCachedProceduralPbrHorizontalPlane(
        proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray, primarySlotMetadata.x,
        primarySlotMetadata.y, primarySlotMetadata.w, primaryOpticsMetadata.x, primaryTintMetadata.rgb,
        primarySamplingControls, materialCoordinatesMeters.xz, horizontalFootprintMeters, isotropicFootprintMeters,
        grazingAnisotropyScale, true);
#endif

    float3 baseLinearAlbedoRgb = linearAlbedoRgb;
    float baseInputRoughness = inputRoughness;
    float3 relativeAlbedoScale = primarySample.relativeMineralAlbedoScale;
    float3 chartSpaceHeightGradient = primarySample.chartSpaceHeightGradient;
    float microHeight = primarySample.microHeight;
    float bakedRoughness = primarySample.bakedRoughness;
    float cavityAmbientOcclusion = primarySample.cavityAmbientOcclusion;
    float porosity = primarySlotMetadata.z;
    float reliefAmplitude = primarySlotMetadata.w;
    float velvetScatterWeight = primaryOpticsMetadata.z;
    float crystalSparkleStrength = primaryOpticsMetadata.w;
    float recipeBaseRoughness = primaryTintMetadata.w;
    const float primaryBedrockLaneWeight = primaryOpticalRow.fallbackMicrostructureLane <= 4u ? 1.0 : 0.0;
    float snowIceCover = 0.0;
#ifdef DERIVEAN_DEFERRED_TILE_DUAL_MATERIAL
    const float secondaryBedrockLaneWeight = secondaryOpticalRow.fallbackMicrostructureLane <= 4u ? 1.0 : 0.0;
    float bedrockWeight = saturate(lerp(primaryBedrockLaneWeight, secondaryBedrockLaneWeight, secondaryMatterBlend));
    float resolvedMetallic =
        lerp(primaryOpticalRow.metallic, secondaryOpticalRow.metallic, saturate(secondaryMatterBlend));
    blendCachedProceduralSecondaryMatterSample(
        proceduralPbrCacheUniforms, proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray,
        clampedPrimaryClass, clampedSecondaryClass, secondaryMatterBlend, primarySlotMetadata, primaryOpticsMetadata,
        primaryTintMetadata, primaryOpticalRow, secondaryOpticalRow, linearAlbedoRgb, inputRoughness,
        materialCoordinatesMeters, stratigraphicHeightMeters, stratigraphicDipExposure, surfaceNormalChartUnit,
        horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters, grazingAnisotropyScale,
        fractureProximity, analyticalScaledCurvature, primarySample.microHeight, baseLinearAlbedoRgb,
        baseInputRoughness, relativeAlbedoScale, chartSpaceHeightGradient, microHeight, bakedRoughness,
        cavityAmbientOcclusion, porosity, reliefAmplitude, velvetScatterWeight, crystalSparkleStrength,
        recipeBaseRoughness, snowIceCover, bedrockWeight, resolvedMetallic);
#else
    float bedrockWeight = primaryBedrockLaneWeight;
    float resolvedMetallic = primaryOpticalRow.metallic;
#endif

#ifdef DERIVEAN_DEFERRED_TILE_ALLOW_WETNESS
    const float resolvedWaterContact = inputWaterContactProximity;
    const float resolvedWetness = saturate(inputWetness);
#else
    const float resolvedWaterContact = 0.0;
    const float resolvedWetness = 0.0;
#endif
    const half restActivityHalf = half(evaluateRestAreaDetailActivity(
        materialCoordinatesMeters, surfaceGrid, resolvedWaterContact, saturate(rawUpwardCosine), 0.0));
    const float restAreaDetailActivity = float(restActivityHalf);
    const half3 tileAlbedoScaleHalf = lerp(
        half3(1.0h, 1.0h, 1.0h), half3(clamp(relativeAlbedoScale, float3(0.25), float3(2.0))),
        clamp(restActivityHalf, half(0.38h), half(1.15h)));
    float3 shadedAlbedo = float3(clamp(
        half3(saturate(baseLinearAlbedoRgb)) * tileAlbedoScaleHalf,
        half3(0.0015h, 0.0015h, 0.0015h), half3(0.96h, 0.96h, 0.96h)));
    const half tileRoughnessDeltaHalf = clamp(
        half(bakedRoughness - recipeBaseRoughness) * lerp(half(0.65h), half(1.05h), saturate(restActivityHalf)),
        half(-0.08h), half(0.35h));
    const half tileBaseRoughnessHalf = half(clamp(baseInputRoughness, 0.08, 0.98));
    const half tileMatteFloorHalf =
        (tileBaseRoughnessHalf >= half(0.78h) && resolvedMetallic < 0.15)
            ? max(tileBaseRoughnessHalf - half(0.04h), half(0.78h))
            : half(0.10h);
    float resolvedRoughness = float(clamp(tileBaseRoughnessHalf + tileRoughnessDeltaHalf, tileMatteFloorHalf, half(0.97h)));

    float effectiveFilmWetness = 0.0;
    float wetNormalFlattening = 1.0;
#ifdef DERIVEAN_DEFERRED_TILE_ALLOW_WETNESS
    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0
        : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float bakedMoistureFraction = proceduralPbrCacheUniforms.regionalMoistureAndReserved.x;
    applyPorosityDrivenSurfaceWetness(
        inputWetness, bakedMoistureFraction, porosity, microHeight, velvetScatterWeight, 0.0, slopeGradient,
        shadedAlbedo, resolvedRoughness, effectiveFilmWetness, wetNormalFlattening);
#endif

    const float signedMicroHeight = microHeight * 2.0 - 1.0;
    const float combinedStructuralOcclusion =
        saturate(cavityAmbientOcclusion * min(saturate(bakedVolumetricOcclusion), ambientOcclusion));
    const float resolvedCurvature = tileHasCurvature ? analyticalScaledCurvature : 0.0;
#if !defined(DERIVEAN_DEFERRED_TILE_ALLOW_WETNESS) && !defined(DERIVEAN_DEFERRED_TILE_FULL_TRIPLANAR)
    // Dry horizontal tiles satisfy dot(normal, radialUp) >= 0.831 > 0.76 and waterContact == 0, so passing radialUpUnit
    // preserves exact upwardSlopeEligibility == 1.0 while dead-stripping steep-wall 3D noise and capillary shoreline.
    const float3 weatheringNormalUnit = radialUpUnit;
#else
    const float3 weatheringNormalUnit = surfaceNormalUnit;
#endif
    const SurfaceProceduralWeatheringResult weathering = applyProceduralSurfaceWeathering(
        shadedAlbedo, resolvedRoughness, effectiveFilmWetness, wetNormalFlattening, resolvedWetness,
        resolvedWaterContact, fractureProximity, signedMicroHeight, cavityAmbientOcclusion,
        combinedStructuralOcclusion, velvetScatterWeight, bedrockWeight, 0.0, 0.0, surfaceTemperatureKelvin,
        materialCoordinatesMeters, stratigraphicHeightMeters, surfaceGrid, weatheringNormalUnit, radialUpUnit,
        resolvedCurvature, horizontalFootprintMeters, verticalFootprintMeters, weatheringAndHazeParameters);

    const float cavityDepthScale =
        saturate(0.35 + 0.65 * reliefAmplitude) * lerp(0.55, 1.05, saturate(restAreaDetailActivity));
    BakedProceduralTerrainMaterialCore tileCore;
    tileCore.linearAlbedoRgb = min(weathering.albedoRgb, float3(0.98, 0.98, 0.98));
    tileCore.perceptualRoughness = weathering.roughness;
    tileCore.combinedChartHeightGradient =
        chartSpaceHeightGradient * (restAreaDetailActivity * weathering.edgeBevelNormalSoftening) +
        weathering.macroChartHeightGradient;
    tileCore.rawChartHeightGradient = chartSpaceHeightGradient;
    tileCore.wetNormalFlattening = weathering.wetNormalFlattening;
    tileCore.microHeight = microHeight;
    tileCore.rawCavityAmbientOcclusion = cavityAmbientOcclusion;
    tileCore.resolvedCavityAmbientOcclusion =
        clamp(lerp(1.0 - 0.16 * cavityDepthScale, 1.0, cavityAmbientOcclusion), 0.84, 1.0);
    tileCore.effectiveFilmWetness = weathering.effectiveFilmWetness;
    tileCore.reliefAmplitude = reliefAmplitude;
    tileCore.restAreaDetailActivity = restAreaDetailActivity;
    tileCore.crystalSparkleStrength = crystalSparkleStrength;
    tileCore.bedrockWeight = bedrockWeight;
    tileCore.snowIceCover = 0.0;
    tileCore.vegetationVelvetWeight = velvetScatterWeight;
    tileCore.metallic = saturate(resolvedMetallic * (1.0 - velvetScatterWeight));
    return finalizeDeferredTerrainMatterFromCore(
        tileCore, materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, eastTangentUnit, southTangentUnit,
        surfaceNormalChartUnit, sunDirectionChartUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters,
        isotropicFootprintMeters, surfaceTemperatureKelvin, 0.0, surfaceGrid, false);
}
#endif

VolumetricMatterShadingResult evaluateCachedOrProceduralTerrainMatterShading(
    ResolvedTerrainMatterInputs terrainInputs, uint packedMatterClasses, float3 effectiveSurfaceNormalUnit,
    float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float eyeDistanceMeters,
    float ambientOcclusion, uint4 surfaceGrid, float4 surfaceWeatheringAndValleyHazeParameters
) {
    uint primaryMatterClass = 0u;
    uint secondaryMatterClass = 0u;
    float secondaryMatterBlend = 0.0;
    unpackResolvedMatterClassesAndBlend(packedMatterClasses, primaryMatterClass, secondaryMatterClass,
                                        secondaryMatterBlend);
    const uint clampedPrimaryClass = min(primaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const bool cachedSlotReady =
        proceduralPbrCacheUniforms.cacheStatusAndCounts.x != 0u &&
        proceduralPbrCacheUniforms.matterClassSlotAndScale[clampedPrimaryClass].x >= 0.0;
    if (cachedSlotReady) {
        const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
        const float3 southTangentUnit = cross(eastTangentUnit, radialUpUnit);
        const float3 surfaceNormalChartUnit = float3(
            dot(effectiveSurfaceNormalUnit, eastTangentUnit), dot(effectiveSurfaceNormalUnit, radialUpUnit),
            dot(effectiveSurfaceNormalUnit, southTangentUnit));
        const float3 sunDirectionChartUnit = float3(
            dot(sunDirectionUnit, eastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
            dot(sunDirectionUnit, southTangentUnit));
        const float isotropicFootprintMeters = max(terrainInputs.isotropicFootprintMeters, 1.0e-3);
        const float grazingAnisotropyScale =
            1.0 / clamp(abs(dot(effectiveSurfaceNormalUnit, viewDirectionUnit)), 0.25, 1.0);
        const BakedProceduralTerrainMaterialCore materialCore = evaluateProceduralTerrainMaterialCore(
            proceduralPbrCacheUniforms, proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray,
            terrainInputs, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend, effectiveSurfaceNormalUnit,
            radialUpUnit, surfaceNormalChartUnit, grazingAnisotropyScale, ambientOcclusion, surfaceGrid,
            surfaceWeatheringAndValleyHazeParameters);
        return finalizeDeferredTerrainMatterFromCore(
            materialCore, terrainInputs.materialCoordinatesMeters, effectiveSurfaceNormalUnit, radialUpUnit,
            eastTangentUnit, southTangentUnit, surfaceNormalChartUnit, sunDirectionChartUnit, viewDirectionUnit,
            sunDirectionUnit, eyeDistanceMeters, isotropicFootprintMeters, terrainInputs.surfaceTemperatureKelvin,
            saturate(terrainInputs.moltenPlateWeight), surfaceGrid, true);
    }
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    // FastFroxel PSO is selected only when ProceduralPbrTextureCache is ready; keep a lightweight dielectric
    // fallback for any transient unbaked slot so heavy 600-line analytical noise never bloats VGPR occupancy.
    VolumetricMatterShadingResult fallbackResult;
    fallbackResult.albedoRgb = min(terrainInputs.linearAlbedoRgb, float3(0.98, 0.98, 0.98));
    fallbackResult.perturbedNormalUnit = effectiveSurfaceNormalUnit;
    fallbackResult.resolvedOpticalChannels = float4(
        clamp(terrainInputs.roughness, 0.10, 0.97), saturate(terrainInputs.wetness),
        saturate(terrainInputs.primarySurfaceWeights.x),
        saturate(terrainInputs.cryosphereAndSandWeights.x + terrainInputs.cryosphereAndSandWeights.y));
    fallbackResult.unresolvedNormalVariance = 0.0;
    fallbackResult.snowCrystalSparkle = 0.0;
    fallbackResult.cavityAmbientOcclusion = 1.0;
    fallbackResult.directHeightMicroShadow = 1.0;
    fallbackResult.vegetationVelvetWeight = 0.0;
    fallbackResult.metallic = lerp(lookupSurfaceMatterOpticalRow(primaryMatterClass).metallic,
                                   lookupSurfaceMatterOpticalRow(secondaryMatterClass).metallic, secondaryMatterBlend);
    return fallbackResult;
#else
    VolumetricMatterShadingResult analytical = evaluateVolumetricMatterShading(
        terrainInputs, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters,
        ambientOcclusion, surfaceGrid, surfaceWeatheringAndValleyHazeParameters);
    const float blendedMetallic = lerp(lookupSurfaceMatterOpticalRow(primaryMatterClass).metallic,
                                       lookupSurfaceMatterOpticalRow(secondaryMatterClass).metallic,
                                       secondaryMatterBlend);
    analytical.metallic = saturate(blendedMetallic * (1.0 - saturate(analytical.resolvedOpticalChannels.w)) *
                                   (1.0 - saturate(analytical.vegetationVelvetWeight)));
    return analytical;
#endif
}

DeferredTerrainSurfaceState evaluateDeferredTerrainMatterSurfaceState(
    ResolvedSurfaceSample sample, uint tileUniformPrimaryClass, uint tileUniformSecondaryClass, bool tileHasCurvature,
    PlanetSurfaceUniforms uniforms, float3 materialCoordinatesMeters, float3 surfaceNormalUnit, float3 radialUpUnit,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float eyeDistanceMeters, float ambientOcclusion,
    bool applyBandBVirtualTerrainAndRelief
) {
    DeferredTerrainSurfaceState state;
    state.surfaceTemperatureKelvin = f16tof32(sample.word0.w & 0xFFFFu);
    state.bakedVolumetricOcclusion = float((sample.word0.y >> 24u) & 0xFFu) * (1.0 / 255.0);

#ifdef DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING
    VolumetricMatterShadingResult virtualTerrainResult = (VolumetricMatterShadingResult)0;
    float virtualTerrainBlendWeight = 0.0;
    const bool hasVirtualTerrainHit =
        applyBandBVirtualTerrainAndRelief &&
        trySampleVirtualTerrainMaterialDirect(
            virtualTerrainStateBuffer, virtualTerrainPageTableBuffer, virtualTerrainAlbedoRoughnessAtlasTexture,
            virtualTerrainNormalDetailAtlasTexture, proceduralPbrCacheUniforms, sample, materialCoordinatesMeters,
            surfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters,
            uniforms.surfaceGrid, virtualTerrainResult, virtualTerrainBlendWeight);
    if (hasVirtualTerrainHit && virtualTerrainBlendWeight >= 0.999) {
        state.matterShading = virtualTerrainResult;
        return state;
    }
#endif

#ifdef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
    uint primaryMatterClass = 0u;
    uint secondaryMatterClass = 0u;
    float secondaryMatterBlend = 0.0;
    unpackResolvedMatterClassesAndBlend(sample.word1.z, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend);
    const uint clampedPrimaryClass = (tileUniformPrimaryClass < surfaceMatterClassCount)
        ? tileUniformPrimaryClass
        : min(primaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const bool cachedSlotReady =
        proceduralPbrCacheUniforms.cacheStatusAndCounts.x != 0u &&
        proceduralPbrCacheUniforms.matterClassSlotAndScale[clampedPrimaryClass].x >= 0.0;

    float3 linearAlbedoRgb = float3(0.0, 0.0, 0.0);
    float bakedOcclusion = 1.0;
    unpackGamma2AlbedoAndOcclusionUnorm8x4(sample.word0.y, linearAlbedoRgb, bakedOcclusion);
    const float4 opticalParameters = unpackUnorm8x4Words(sample.word0.z);
    state.bakedVolumetricOcclusion = bakedOcclusion;
    if (cachedSlotReady) {
        float horizontalFootprintMeters = 0.0;
        float verticalFootprintMeters = 0.0;
        float isotropicFootprintMeters = 0.0;
        float stratigraphicHeightMeters = 0.0;
        float stratigraphicDipExposure = 0.0;
        float fractureProximity = 0.0;
        float analyticalScaledCurvature = 0.0;
        unpackFastTileTerrainSampleMetrics(
            sample, materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, horizontalFootprintMeters,
            verticalFootprintMeters, isotropicFootprintMeters, stratigraphicHeightMeters, stratigraphicDipExposure,
            fractureProximity, analyticalScaledCurvature);
        state.matterShading = evaluateFastDaylightTileCachedTerrainShading(
            tileUniformPrimaryClass, tileUniformSecondaryClass, tileHasCurvature, materialCoordinatesMeters,
            linearAlbedoRgb, bakedOcclusion, opticalParameters.x, opticalParameters.y, opticalParameters.w,
            state.surfaceTemperatureKelvin, horizontalFootprintMeters, verticalFootprintMeters,
            isotropicFootprintMeters, stratigraphicHeightMeters, stratigraphicDipExposure, fractureProximity,
            analyticalScaledCurvature, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend,
            surfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, ambientOcclusion,
            uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);
    } else {
        VolumetricMatterShadingResult fastFallback;
        fastFallback.albedoRgb = min(linearAlbedoRgb, float3(0.98, 0.98, 0.98));
        fastFallback.perturbedNormalUnit = surfaceNormalUnit;
        fastFallback.resolvedOpticalChannels = float4(clamp(opticalParameters.x, 0.10, 0.97), 0.0, 1.0, 0.0);
        fastFallback.unresolvedNormalVariance = 0.0;
        fastFallback.snowCrystalSparkle = 0.0;
        fastFallback.cavityAmbientOcclusion = 1.0;
        fastFallback.directHeightMicroShadow = 1.0;
        fastFallback.vegetationVelvetWeight = 0.0;
        fastFallback.metallic = lookupSurfaceMatterOpticalRow(clampedPrimaryClass).metallic;
        state.matterShading = fastFallback;
    }
#else
    ResolvedTerrainMatterInputs terrainInputs =
        unpackResolvedTerrainMatterInputs(sample, materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit);
    float3 effectiveSurfaceNormalUnit = surfaceNormalUnit;
    float reliefCavityOcclusion = 1.0;
    float reliefDirectSelfShadow = 1.0;
    if (applyBandBVirtualTerrainAndRelief) {
        const float stratigraphicHeightOffsetMeters =
            terrainInputs.stratigraphicHeightMeters - materialCoordinatesMeters.y;
        const float bedrockAndTalusWeight =
            saturate(terrainInputs.primarySurfaceWeights.x + terrainInputs.primarySurfaceWeights.y);
        const BandBReliefParallaxResult relief = evaluateBandBSteepWallReliefParallax(
            materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, viewDirectionUnit,
            sunDirectionUnit, eyeDistanceMeters, max(terrainInputs.isotropicFootprintMeters, 0.05),
            stratigraphicHeightOffsetMeters, terrainInputs.stratigraphicGradientDirectionChart, bedrockAndTalusWeight);
        if (relief.activeWeight > 1.0e-3) {
            terrainInputs.materialCoordinatesMeters = relief.displacedChartPointMeters;
            terrainInputs.stratigraphicHeightMeters =
                relief.displacedChartPointMeters.y + stratigraphicHeightOffsetMeters;
            effectiveSurfaceNormalUnit = relief.perturbedWorldNormalUnit;
            reliefCavityOcclusion = relief.cavityAmbientOcclusion;
            reliefDirectSelfShadow = relief.directSelfShadowVisibility;
        }
    }
    state.bakedVolumetricOcclusion = terrainInputs.bakedVolumetricOcclusion;
    state.matterShading = evaluateCachedOrProceduralTerrainMatterShading(
        terrainInputs, sample.word1.z, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
        eyeDistanceMeters, ambientOcclusion, uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);
    state.matterShading.cavityAmbientOcclusion *= reliefCavityOcclusion;
    state.matterShading.directHeightMicroShadow *= reliefDirectSelfShadow;
#endif

#ifdef DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING
    if (hasVirtualTerrainHit) {
        state.matterShading =
            blendTerrainMatterShadingResults(state.matterShading, virtualTerrainResult, virtualTerrainBlendWeight);
    }
#endif
    return state;
}
