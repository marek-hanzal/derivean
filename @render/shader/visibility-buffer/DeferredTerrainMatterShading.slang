// Cohesive deferred solid-matter terrain PBR shading helper (254 lines): hardware-mipmapped 8x-anisotropic Toksvig
// tiles from ProceduralPbrTextureCache with crevice-first Height-Blend, Rest Areas detail modulation, porosity wetness,
// uniform 28-class metallic/dielectric response, and analytical fallback when cache slots are unbaked.
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceProceduralWeathering.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "visibility-buffer/DeferredBandBReliefPom.slang"
#include "visibility-buffer/DeferredTerrainMatterBlendHelpers.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

VolumetricMatterShadingResult evaluateCachedProceduralTerrainMatterShading(
    ResolvedTerrainMatterInputs input, uint primaryMatterClass, uint secondaryMatterClass, float secondaryMatterBlend,
    float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, float ambientOcclusion, uint4 surfaceGrid, float4 weatheringAndHazeParameters
) {
    const uint clampedPrimaryClass = min(primaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const uint clampedSecondaryClass = min(secondaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const float4 primarySlotMetadata = proceduralPbrCacheUniforms.matterClassSlotAndScale[clampedPrimaryClass];
    const float4 primaryOpticsMetadata = proceduralPbrCacheUniforms.matterClassOpticalModulation[clampedPrimaryClass];
    const float4 primaryTintMetadata = proceduralPbrCacheUniforms.matterClassMineralogyReferenceTint[clampedPrimaryClass];
    const float4 primarySamplingControls = proceduralPbrCacheUniforms.matterClassSamplingControls[clampedPrimaryClass];
    const SurfaceMatterOpticalRow primaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedPrimaryClass);
    const SurfaceMatterOpticalRow secondaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedSecondaryClass);

    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = cross(eastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, southTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, eastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, southTangentUnit));

    const float horizontalFootprintMeters = max(input.horizontalFootprintMeters, 1.0e-3);
    const float verticalFootprintMeters = max(input.verticalFootprintMeters, 1.0e-3);
    const float isotropicFootprintMeters = max(input.isotropicFootprintMeters, 1.0e-3);
    const float grazingAnisotropyScale = 1.0 / clamp(abs(dot(surfaceNormalUnit, viewDirectionUnit)), 0.25, 1.0);
    const TriplanarProceduralPbrSample primarySample = sampleCachedProceduralPbrTriplanar(
        proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray, primarySlotMetadata.x,
        primarySlotMetadata.y, primarySlotMetadata.w, primaryOpticsMetadata.x, primaryTintMetadata.rgb,
        primarySamplingControls, input.materialCoordinatesMeters, input.stratigraphicHeightMeters,
        input.stratigraphicDipExposure, surfaceNormalChartUnit, horizontalFootprintMeters, verticalFootprintMeters,
        isotropicFootprintMeters, grazingAnisotropyScale);

    float3 baseLinearAlbedoRgb = input.linearAlbedoRgb;
    float baseInputRoughness = input.roughness;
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
    float bedrockWeight = saturate(input.primarySurfaceWeights.x);
    float snowIceCover = saturate(input.cryosphereAndSandWeights.x + input.cryosphereAndSandWeights.y);
    float resolvedMetallic =
        lerp(primaryOpticalRow.metallic, secondaryOpticalRow.metallic, saturate(secondaryMatterBlend));

    blendCachedProceduralSecondaryMatterSample(
        clampedPrimaryClass, clampedSecondaryClass, secondaryMatterBlend, primarySlotMetadata, primaryOpticsMetadata,
        primaryTintMetadata, primaryOpticalRow, secondaryOpticalRow, input.linearAlbedoRgb, input.roughness,
        input.materialCoordinatesMeters, input.stratigraphicHeightMeters, input.stratigraphicDipExposure,
        surfaceNormalChartUnit, horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters,
        grazingAnisotropyScale, input.fractureProximity, input.analyticalScaledCurvature, primarySample.microHeight,
        baseLinearAlbedoRgb, baseInputRoughness, relativeAlbedoScale, chartSpaceHeightGradient, microHeight,
        bakedRoughness, cavityAmbientOcclusion, porosity, reliefAmplitude, velvetScatterWeight, crystalSparkleStrength,
        recipeBaseRoughness, snowIceCover, bedrockWeight, resolvedMetallic);

    const float rawUpwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    const float restAreaDetailActivity = evaluateRestAreaDetailActivity(
        input.materialCoordinatesMeters, surfaceGrid, input.waterContactProximity, saturate(rawUpwardCosine),
        snowIceCover);
    const float3 modulatedRelativeAlbedoScale =
        lerp(float3(1.0, 1.0, 1.0), relativeAlbedoScale, clamp(restAreaDetailActivity, 0.38, 1.15));
    float3 shadedAlbedo = clamp(baseLinearAlbedoRgb * modulatedRelativeAlbedoScale, float3(0.0015), float3(0.96));
    const float toksvigAndGrainRoughnessDelta =
        clamp((bakedRoughness - recipeBaseRoughness) * lerp(0.65, 1.05, saturate(restAreaDetailActivity)), -0.08, 0.35);
    const float matteDryFloor =
        (baseInputRoughness >= 0.78 && resolvedMetallic < 0.15) ? max(baseInputRoughness - 0.04, 0.78) : 0.10;
    float resolvedRoughness = clamp(baseInputRoughness + toksvigAndGrainRoughnessDelta, matteDryFloor, 0.97);

    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0
        : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    float effectiveFilmWetness = 0.0;
    float wetNormalFlattening = 1.0;
    const float bakedMoistureFraction =
        proceduralPbrCacheUniforms.regionalMoistureAndReserved.x * (1.0 - snowIceCover);
    applyPorosityDrivenSurfaceWetness(
        input.wetness, bakedMoistureFraction, porosity, microHeight, velvetScatterWeight, snowIceCover, slopeGradient,
        shadedAlbedo, resolvedRoughness, effectiveFilmWetness, wetNormalFlattening);

    const float signedMicroHeight = microHeight * 2.0 - 1.0;
    const float combinedStructuralOcclusion =
        saturate(cavityAmbientOcclusion * min(saturate(input.bakedVolumetricOcclusion), ambientOcclusion));
    const SurfaceProceduralWeatheringResult weathering = applyProceduralSurfaceWeathering(
        shadedAlbedo, resolvedRoughness, effectiveFilmWetness, wetNormalFlattening, saturate(input.wetness),
        input.waterContactProximity, input.fractureProximity, signedMicroHeight, cavityAmbientOcclusion,
        combinedStructuralOcclusion, velvetScatterWeight, bedrockWeight, snowIceCover, saturate(input.moltenPlateWeight),
        input.surfaceTemperatureKelvin, input.materialCoordinatesMeters, input.stratigraphicHeightMeters, surfaceGrid,
        surfaceNormalUnit, radialUpUnit, input.analyticalScaledCurvature, horizontalFootprintMeters,
        verticalFootprintMeters, weatheringAndHazeParameters);
    shadedAlbedo = weathering.albedoRgb;
    resolvedRoughness = weathering.roughness;
    effectiveFilmWetness = weathering.effectiveFilmWetness;
    wetNormalFlattening = weathering.wetNormalFlattening;

    const float3 combinedChartHeightGradient =
        chartSpaceHeightGradient * (restAreaDetailActivity * weathering.edgeBevelNormalSoftening) +
        weathering.macroChartHeightGradient;
    float3 perturbedNormalUnit = surfaceNormalUnit;
    float grazingNormalVariance = 0.0;
    applyGrazingAntialiasedNormalPerturbation(
        combinedChartHeightGradient, eastTangentUnit, radialUpUnit, southTangentUnit, surfaceNormalUnit,
        viewDirectionUnit, sunDirectionUnit, wetNormalFlattening, isotropicFootprintMeters, perturbedNormalUnit,
        grazingNormalVariance);

    const float sunCosineOverSurface = saturate(dot(surfaceNormalChartUnit, sunDirectionChartUnit));
    const float grazingSunFactor =
        (1.0 - smoothstep(0.08, 0.62, sunCosineOverSurface)) * smoothstep(0.01, 0.08, sunCosineOverSurface);
    const float microOccludedFraction =
        saturate(dot(chartSpaceHeightGradient, sunDirectionChartUnit) * 0.30 + saturate(0.5 - microHeight) * 0.55) *
        grazingSunFactor * saturate(reliefAmplitude) * saturate(restAreaDetailActivity);
    const float directHeightMicroShadow = clamp(1.0 - 0.22 * microOccludedFraction, 0.84, 1.0);
    const float physicalMicroGlint = evaluatePhysicalSurfaceMicroGlint(
        input.materialCoordinatesMeters, surfaceGrid, perturbedNormalUnit, eastTangentUnit, radialUpUnit,
        southTangentUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, isotropicFootprintMeters,
        max(snowIceCover, crystalSparkleStrength * 0.45), effectiveFilmWetness, velvetScatterWeight,
        input.surfaceTemperatureKelvin, saturate(input.moltenPlateWeight));

    VolumetricMatterShadingResult result;
    result.albedoRgb = min(shadedAlbedo, float3(0.98, 0.98, 0.98));
    result.perturbedNormalUnit = perturbedNormalUnit;
    result.resolvedOpticalChannels = float4(resolvedRoughness, effectiveFilmWetness, bedrockWeight, snowIceCover);
    result.unresolvedNormalVariance = grazingNormalVariance;
    result.snowCrystalSparkle = physicalMicroGlint;
    const float cavityDepthScale =
        saturate(0.35 + 0.65 * reliefAmplitude) * lerp(0.55, 1.05, saturate(restAreaDetailActivity));
    result.cavityAmbientOcclusion = clamp(lerp(1.0 - 0.16 * cavityDepthScale, 1.0, cavityAmbientOcclusion), 0.84, 1.0);
    result.directHeightMicroShadow = directHeightMicroShadow;
    result.vegetationVelvetWeight = velvetScatterWeight;
    result.metallic = saturate(resolvedMetallic * (1.0 - snowIceCover) * (1.0 - velvetScatterWeight));
    return result;
}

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
    const bool cachedSlotReady =
        proceduralPbrCacheUniforms.cacheStatusAndCounts.x != 0u &&
        proceduralPbrCacheUniforms
            .matterClassSlotAndScale[min(primaryMatterClass, proceduralPbrMatterClassCount - 1u)]
            .x >= 0.0;
    if (cachedSlotReady) {
        return evaluateCachedProceduralTerrainMatterShading(
            terrainInputs, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend,
            effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters,
            ambientOcclusion, surfaceGrid, surfaceWeatheringAndValleyHazeParameters);
    }
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    // FastFroxel PSO is selected only when ProceduralPbrTextureCache is ready; keep a lightweight dielectric fallback
    // for any transient unbaked slot so heavy 600-line analytical noise never bloats FastFroxel VGPR occupancy.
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
                                   lookupSurfaceMatterOpticalRow(secondaryMatterClass).metallic,
                                   secondaryMatterBlend);
    return fallbackResult;
#else
    VolumetricMatterShadingResult analytical = evaluateVolumetricMatterShading(
        terrainInputs, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
        eyeDistanceMeters, ambientOcclusion, surfaceGrid, surfaceWeatheringAndValleyHazeParameters);
    const float blendedMetallic = lerp(lookupSurfaceMatterOpticalRow(primaryMatterClass).metallic,
                                       lookupSurfaceMatterOpticalRow(secondaryMatterClass).metallic,
                                       secondaryMatterBlend);
    analytical.metallic = saturate(blendedMetallic * (1.0 - saturate(analytical.resolvedOpticalChannels.w)) *
                                   (1.0 - saturate(analytical.vegetationVelvetWeight)));
    return analytical;
#endif
}

float3 evaluateDeferredTerrainMatterRadiance(
    ResolvedSurfaceSample sample, PlanetSurfaceUniforms uniforms, float3 materialCoordinatesMeters,
    float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float3 directSolarIrradianceOverPi, float3 moonDirectionUnit, float3 directMoonIrradianceOverPi,
    float3 diffuseSkyAndBounceIrradiance, SurfaceFlashlightLightSample flashlightSample, float eyeDistanceMeters,
    float ambientOcclusion, bool applyBandBSteepWallRelief, out float emissionTemperatureKelvinOut,
    float3 screenSpaceMicroBounceIrradianceRgb = float3(0.0, 0.0, 0.0)
) {
    ResolvedTerrainMatterInputs terrainInputs =
        unpackResolvedTerrainMatterInputs(sample, materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit);
    float3 effectiveSurfaceNormalUnit = surfaceNormalUnit;
    float reliefCavityOcclusion = 1.0;
    float reliefDirectSelfShadow = 1.0;
    if (applyBandBSteepWallRelief) {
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

    const VolumetricMatterShadingResult matterShading = evaluateCachedOrProceduralTerrainMatterShading(
        terrainInputs, sample.word1.z, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
        eyeDistanceMeters, ambientOcclusion, uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);

    const float resolvedCavityAmbientOcclusion = matterShading.cavityAmbientOcclusion * reliefCavityOcclusion;
    const float resolvedDirectHeightMicroShadow = matterShading.directHeightMicroShadow * reliefDirectSelfShadow;
    emissionTemperatureKelvinOut = terrainInputs.surfaceTemperatureKelvin;

    const float combinedIndirectOcclusion = saturate(
        resolvedCavityAmbientOcclusion * min(saturate(terrainInputs.bakedVolumetricOcclusion), ambientOcclusion));
    return evaluateDielectricSolidSurfaceRadiance(
        matterShading.albedoRgb, matterShading.perturbedNormalUnit, surfaceNormalUnit, viewDirectionUnit,
        matterShading.resolvedOpticalChannels, matterShading.unresolvedNormalVariance,
        matterShading.snowCrystalSparkle, diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi,
        moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample, resolvedCavityAmbientOcclusion,
        combinedIndirectOcclusion, resolvedDirectHeightMicroShadow, true, matterShading.vegetationVelvetWeight,
        matterShading.metallic, screenSpaceMicroBounceIrradianceRgb);
}
