// Terrain solid-matter PBR + #604 weathering + Band B 5-step POM relief for the Single Fullscreen Deferred Shading Pass
// (shared by FastFroxel and Full deferred shading specializations).
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "visibility-buffer/DeferredBandBReliefPom.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

float3 evaluateDeferredTerrainMatterRadiance(
    ResolvedSurfaceSample sample, PlanetSurfaceUniforms uniforms, float3 materialCoordinatesMeters,
    float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float3 directSolarIrradianceOverPi, float3 moonDirectionUnit, float3 directMoonIrradianceOverPi,
    float3 diffuseSkyAndBounceIrradiance, SurfaceFlashlightLightSample flashlightSample, float eyeDistanceMeters,
    float screenSpaceOcclusion, bool applyBandBSteepWallRelief, out float emissionTemperatureKelvinOut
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

    const VolumetricMatterShadingResult matterShading = evaluateVolumetricMatterShading(
        terrainInputs, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
        eyeDistanceMeters, screenSpaceOcclusion, uniforms.surfaceGrid,
        uniforms.surfaceWeatheringAndValleyHazeParameters);
    const float resolvedCavityAmbientOcclusion = matterShading.cavityAmbientOcclusion * reliefCavityOcclusion;
    const float resolvedDirectHeightMicroShadow = matterShading.directHeightMicroShadow * reliefDirectSelfShadow;
    emissionTemperatureKelvinOut = terrainInputs.surfaceTemperatureKelvin;

    const float combinedIndirectOcclusion = saturate(
        resolvedCavityAmbientOcclusion * min(saturate(terrainInputs.bakedVolumetricOcclusion), screenSpaceOcclusion));
    return evaluateDielectricSolidSurfaceRadiance(
        matterShading.albedoRgb, matterShading.perturbedNormalUnit, surfaceNormalUnit, viewDirectionUnit,
        matterShading.resolvedOpticalChannels, matterShading.unresolvedNormalVariance,
        matterShading.snowCrystalSparkle, diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi,
        moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample, resolvedCavityAmbientOcclusion,
        combinedIndirectOcclusion, resolvedDirectHeightMicroShadow, true, matterShading.vegetationVelvetWeight);
}
