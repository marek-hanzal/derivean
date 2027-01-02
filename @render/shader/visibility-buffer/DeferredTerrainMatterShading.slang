// Deferred solid-matter terrain PBR shading helper (strictly <= 250 lines): 1-fetch-per-atlas Sparse Virtual Terrain
// Texturing (Barrett 2008; van Waveren 2009) with seamless fallback into shared ProceduralPbrTextureCache dual-scale
// stochastic triplanar Height-Blend, Rest Areas detail modulation, porosity wetness, and uniform 28-class optics.
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "virtual-terrain-texturing/EvaluateVirtualTerrainMaterialCore.slang"
#include "visibility-buffer/DeferredBandBReliefPom.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#ifdef DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING
#include "virtual-terrain-texturing/SampleVirtualTerrainTexture.slang"
#endif

VolumetricMatterShadingResult evaluateCachedProceduralTerrainMatterShading(
    ResolvedTerrainMatterInputs input, uint primaryMatterClass, uint secondaryMatterClass, float secondaryMatterBlend,
    float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, float ambientOcclusion, uint4 surfaceGrid, float4 weatheringAndHazeParameters
) {
    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = cross(eastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, southTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, eastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, southTangentUnit));

    const float isotropicFootprintMeters = max(input.isotropicFootprintMeters, 1.0e-3);
    const float grazingAnisotropyScale = 1.0 / clamp(abs(dot(surfaceNormalUnit, viewDirectionUnit)), 0.25, 1.0);
    const BakedProceduralTerrainMaterialCore materialCore = evaluateProceduralTerrainMaterialCore(
        proceduralPbrCacheUniforms, proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray, input,
        primaryMatterClass, secondaryMatterClass, secondaryMatterBlend, surfaceNormalUnit, radialUpUnit,
        surfaceNormalChartUnit, grazingAnisotropyScale, ambientOcclusion, surfaceGrid, weatheringAndHazeParameters);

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
    const float physicalMicroGlint = evaluatePhysicalSurfaceMicroGlint(
        input.materialCoordinatesMeters, surfaceGrid, perturbedNormalUnit, eastTangentUnit, radialUpUnit,
        southTangentUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, isotropicFootprintMeters,
        max(materialCore.snowIceCover, materialCore.crystalSparkleStrength * 0.45), materialCore.effectiveFilmWetness,
        materialCore.vegetationVelvetWeight, input.surfaceTemperatureKelvin, saturate(input.moltenPlateWeight));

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
#ifdef DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING
    VolumetricMatterShadingResult virtualTerrainResult = (VolumetricMatterShadingResult)0;
    float virtualTerrainBlendWeight = 0.0;
    const bool hasVirtualTerrainHit =
        applyBandBSteepWallRelief &&
        trySampleVirtualTerrainMaterialDirect(
            virtualTerrainStateBuffer, virtualTerrainPageTableBuffer, virtualTerrainAlbedoRoughnessAtlasTexture,
            virtualTerrainNormalDetailAtlasTexture, proceduralPbrCacheUniforms, sample, materialCoordinatesMeters,
            surfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters,
            uniforms.surfaceGrid, virtualTerrainResult, virtualTerrainBlendWeight);
    if (hasVirtualTerrainHit && virtualTerrainBlendWeight >= 0.999) {
        const float bakedVolumetricOcclusion = float((sample.word0.y >> 24u) & 0xFFu) * (1.0 / 255.0);
        emissionTemperatureKelvinOut = f16tof32(sample.word0.w & 0xFFFFu);
        const float combinedIndirectOcclusion = saturate(
            virtualTerrainResult.cavityAmbientOcclusion * min(saturate(bakedVolumetricOcclusion), ambientOcclusion));
        return evaluateDielectricSolidSurfaceRadiance(
            virtualTerrainResult.albedoRgb, virtualTerrainResult.perturbedNormalUnit, surfaceNormalUnit,
            viewDirectionUnit, virtualTerrainResult.resolvedOpticalChannels,
            virtualTerrainResult.unresolvedNormalVariance, virtualTerrainResult.snowCrystalSparkle,
            diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit,
            directMoonIrradianceOverPi, flashlightSample, virtualTerrainResult.cavityAmbientOcclusion,
            combinedIndirectOcclusion, virtualTerrainResult.directHeightMicroShadow, true,
            virtualTerrainResult.vegetationVelvetWeight, virtualTerrainResult.metallic,
            screenSpaceMicroBounceIrradianceRgb);
    }
#endif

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

    VolumetricMatterShadingResult matterShading = evaluateCachedOrProceduralTerrainMatterShading(
        terrainInputs, sample.word1.z, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
        eyeDistanceMeters, ambientOcclusion, uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);
#ifdef DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING
    if (hasVirtualTerrainHit) {
        matterShading =
            blendTerrainMatterShadingResults(matterShading, virtualTerrainResult, virtualTerrainBlendWeight);
    }
#endif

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
