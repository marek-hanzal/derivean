// Terrain solid-matter PBR + #604 weathering + optional molten-crust plate evaluation for the Single Fullscreen
// Deferred Shading Pass (shared by FastFroxel and Full deferred shading specializations).
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
#include "three-band-terrain/UnifiedArchetypeMagmaShading.slang"
#endif

float3 evaluateDeferredTerrainMatterRadiance(
    ResolvedSurfaceSample sample, PlanetSurfaceUniforms uniforms,
#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    MagmaCrustShaderUniforms magmaCrustUniforms,
#endif
    float3 materialCoordinatesMeters, float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float3 directSolarIrradianceOverPi, float3 moonDirectionUnit,
    float3 directMoonIrradianceOverPi, float3 diffuseSkyAndBounceIrradiance, SurfaceFlashlightLightSample flashlightSample,
    float eyeDistanceMeters, float screenSpaceOcclusion, out float emissionTemperatureKelvinOut
) {
    const ResolvedTerrainMatterInputs terrainInputs =
        unpackResolvedTerrainMatterInputs(sample, materialCoordinatesMeters);
    float3 resolvedAlbedoRgb = float3(0.088, 0.076, 0.070);
    float3 resolvedShadingNormalUnit = surfaceNormalUnit;
    float4 resolvedOpticalChannels = float4(0.76, 0.0, 1.0, 0.0);
    float resolvedUnresolvedNormalVariance = 0.0;
    float resolvedCavityAmbientOcclusion = 1.0;
    float resolvedDirectHeightMicroShadow = 1.0;
    float resolvedSnowCrystalSparkle = 0.0;
    float resolvedVegetationVelvetWeight = 0.0;
    emissionTemperatureKelvinOut = terrainInputs.surfaceTemperatureKelvin;
    float3 riftRimBounceRadianceRgb = float3(0.0, 0.0, 0.0);

#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    const float moltenPlateWeight = saturate(terrainInputs.moltenPlateWeight);
    const bool pureMoltenCrustPixel = magmaCrustUniforms.stateParameters.x > 0.5 && moltenPlateWeight >= 0.999;
    if (!pureMoltenCrustPixel) {
#endif
        const VolumetricMatterShadingResult matterShading = evaluateVolumetricMatterShading(
            terrainInputs, surfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters,
            screenSpaceOcclusion, uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);
        resolvedAlbedoRgb = matterShading.albedoRgb;
        resolvedShadingNormalUnit = matterShading.perturbedNormalUnit;
        resolvedOpticalChannels = matterShading.resolvedOpticalChannels;
        resolvedUnresolvedNormalVariance = matterShading.unresolvedNormalVariance;
        resolvedCavityAmbientOcclusion = matterShading.cavityAmbientOcclusion;
        resolvedDirectHeightMicroShadow = matterShading.directHeightMicroShadow;
        resolvedSnowCrystalSparkle = matterShading.snowCrystalSparkle;
        resolvedVegetationVelvetWeight = matterShading.vegetationVelvetWeight;
#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    }
    if (magmaCrustUniforms.stateParameters.x > 0.5 && moltenPlateWeight > 1.0e-3) {
        const UnifiedArchetypeMagmaSurfaceResult magmaSurface = evaluateUnifiedArchetypeMagmaShading(
            magmaCrustUniforms, moltenPlateWeight, terrainInputs.surfaceTemperatureKelvin, materialCoordinatesMeters.xz,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, surfaceNormalUnit, radialUpUnit, viewDirectionUnit,
            max(terrainInputs.horizontalFootprintMeters, 1.0e-3));
        if (pureMoltenCrustPixel) {
            resolvedAlbedoRgb = magmaSurface.linearAlbedoRgb;
            resolvedOpticalChannels = float4(magmaSurface.roughness, 0.0, 1.0, 0.0);
            resolvedShadingNormalUnit = magmaSurface.shadingNormalUnit;
            resolvedUnresolvedNormalVariance = 0.0;
            resolvedCavityAmbientOcclusion = 1.0;
            resolvedDirectHeightMicroShadow = 1.0;
            emissionTemperatureKelvinOut = magmaSurface.emissionTemperatureKelvin;
            riftRimBounceRadianceRgb = magmaSurface.riftRimBounceRadianceRgb;
        } else if (magmaSurface.activeBlendWeight > 1.0e-3) {
            resolvedAlbedoRgb =
                lerp(resolvedAlbedoRgb, magmaSurface.linearAlbedoRgb, magmaSurface.activeBlendWeight);
            resolvedOpticalChannels.x =
                lerp(resolvedOpticalChannels.x, magmaSurface.roughness, magmaSurface.activeBlendWeight);
            resolvedOpticalChannels.y = lerp(resolvedOpticalChannels.y, 0.0, magmaSurface.activeBlendWeight);
            resolvedShadingNormalUnit = normalize(
                lerp(resolvedShadingNormalUnit, magmaSurface.shadingNormalUnit, magmaSurface.activeBlendWeight));
            resolvedUnresolvedNormalVariance =
                lerp(resolvedUnresolvedNormalVariance, 0.0, magmaSurface.activeBlendWeight);
            resolvedCavityAmbientOcclusion =
                lerp(resolvedCavityAmbientOcclusion, 1.0, magmaSurface.activeBlendWeight);
            resolvedDirectHeightMicroShadow =
                lerp(resolvedDirectHeightMicroShadow, 1.0, magmaSurface.activeBlendWeight);
            emissionTemperatureKelvinOut = lerp(
                emissionTemperatureKelvinOut, magmaSurface.emissionTemperatureKelvin, magmaSurface.activeBlendWeight);
            riftRimBounceRadianceRgb = magmaSurface.riftRimBounceRadianceRgb * magmaSurface.activeBlendWeight;
        }
    }
#endif

    const float combinedIndirectOcclusion = saturate(
        resolvedCavityAmbientOcclusion * min(saturate(terrainInputs.bakedVolumetricOcclusion), screenSpaceOcclusion));
    float3 radiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedoRgb, resolvedShadingNormalUnit, surfaceNormalUnit, viewDirectionUnit, resolvedOpticalChannels,
        resolvedUnresolvedNormalVariance, resolvedSnowCrystalSparkle, diffuseSkyAndBounceIrradiance,
        sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi,
        flashlightSample, resolvedCavityAmbientOcclusion, combinedIndirectOcclusion,
        resolvedDirectHeightMicroShadow, true, resolvedVegetationVelvetWeight);
    radiance += riftRimBounceRadianceRgb * combinedIndirectOcclusion;
    return radiance;
}
