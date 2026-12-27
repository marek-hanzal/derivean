// Unified solid terrain reflection composer shared by PlanetSurface.frag.slang: routes active molten magma-ocean
// crust through per-pixel Voronoi basalt/lava shading and dry land through the physical 7-layer detail stack.
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceMagmaCrustShading.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfacePhysicalLayerStack.slang"

float3 evaluateSolidTerrainReflectedRadiance(
    MagmaCrustShaderUniforms magmaCrustUniforms, Sampler2DArray normalHeightCavityArray,
    Sampler2DArray materialDetailArray, PlanetSurfaceVertexOutput input, uint2 surfaceGridOriginCells,
    uint surfaceCellsPerMeter, float2 chartPositionMeters, float surfaceElevationMeters,
    float shadowOriginElevationMeters, float3 voxelCoordinates, float3 materialDerivativeX, float3 materialDerivativeY,
    float3 positionDerivativeX, float3 positionDerivativeY, float4 soilAndSnowCoverDerivatives,
    float horizontalFootprintMeters, float verticalFootprintMeters, float3 solidMacroNormal, float3 radialUp,
    float3 viewDirectionUnit, float3 sunDirection, float3 directSolarIrradianceOverPi, float3 moonDirectionUnit,
    float3 directMoonIrradianceOverPi, float3 diffuseSkyAndBounceIrradiance,
    SurfaceFlashlightLightSample flashlightSample, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float3 baseSurfaceAlbedo, float mineralGrainScale, float waterWeight, float eyeDistanceMeters, float roofOcclusion,
    float screenSpaceAmbientOcclusion, bool layeredSurfaceEnabled, out float resolvedEmissionTemperatureKelvinOut
) {
    resolvedEmissionTemperatureKelvinOut = input.surfaceThermalAndMeltCrust.w;
    if (waterWeight >= 0.995) {
        return float3(0.0, 0.0, 0.0);
    }
    const MagmaCrustShadingResult magmaShading = evaluateMagmaCrustSurfaceShading(
        magmaCrustUniforms, normalHeightCavityArray, materialDetailArray, input.surfaceThermalAndMeltCrust,
        baseSurfaceAlbedo, chartPositionMeters, voxelCoordinates, surfaceGridOriginCells, surfaceCellsPerMeter,
        materialDerivativeX, materialDerivativeY, solidMacroNormal, radialUp, viewDirectionUnit, sunDirection,
        directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, diffuseSkyAndBounceIrradiance,
        flashlightSample, chartEastWorld, chartUpWorld, chartSouthWorld, horizontalFootprintMeters, eyeDistanceMeters,
        roofOcclusion, screenSpaceAmbientOcclusion);
    resolvedEmissionTemperatureKelvinOut = magmaShading.resolvedTemperatureKelvin;
    if (magmaShading.blendWeight >= 0.99) {
        return magmaShading.reflectedRadianceRgb;
    }

    float4 resolvedOpticalChannels = input.surfaceOpticalChannels;
    resolvedOpticalChannels.y *= 1.0 - smoothstep(0.15, 0.35, shadowOriginElevationMeters - surfaceElevationMeters);
    const bool evaluateLayeredStack = layeredSurfaceEnabled && (waterWeight < 0.98);
    const SurfaceMicroReliefSample microRelief = evaluateSurfaceMicroReliefAndStrata(
        voxelCoordinates, surfaceGridOriginCells, surfaceElevationMeters, horizontalFootprintMeters,
        verticalFootprintMeters, solidMacroNormal, radialUp, viewDirectionUnit, eyeDistanceMeters,
        resolvedOpticalChannels, mineralGrainScale, input.geologicalStructure, evaluateLayeredStack);
    float3 solidRadiance = float3(0.0, 0.0, 0.0);
    if (evaluateLayeredStack) {
        const PreparedSurfaceDetailFrame detailFrame = prepareSurfaceDetailFrame(
            voxelCoordinates, surfaceGridOriginCells, surfaceCellsPerMeter, materialDerivativeX, materialDerivativeY,
            solidMacroNormal, radialUp, viewDirectionUnit, sunDirection, eyeDistanceMeters);
        const SurfacePhysicalLayerResult layeredSurface = evaluatePhysicalSurfaceLayerStack(
            normalHeightCavityArray, materialDetailArray, detailFrame, baseSurfaceAlbedo, resolvedOpticalChannels,
            input.surfaceLayerCoverAndCurvature, input.chunkLayerRegimesAndIce,
            saturate(input.surfaceThermalAndMeltCrust.z), microRelief, solidMacroNormal, radialUp, viewDirectionUnit,
            horizontalFootprintMeters, waterWeight, positionDerivativeX, positionDerivativeY,
            soilAndSnowCoverDerivatives);
        solidRadiance = evaluateDielectricSolidSurfaceRadiance(
            layeredSurface.albedoRgb, layeredSurface.perturbedNormalUnit, solidMacroNormal, viewDirectionUnit,
            layeredSurface.resolvedOpticalChannels, layeredSurface.unresolvedNormalVariance,
            layeredSurface.snowCrystalSparkle, diffuseSkyAndBounceIrradiance, sunDirection,
            directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample,
            layeredSurface.cavityAmbientOcclusion,
            saturate(layeredSurface.cavityAmbientOcclusion * (1.0 - 0.65 * roofOcclusion) * screenSpaceAmbientOcclusion),
            layeredSurface.directHeightMicroShadow, true, layeredSurface.vegetationVelvetWeight);
    } else {
        const float3 solidSurfaceAlbedo = resolveSolidSurfaceAlbedoWithMicroSnow(
            baseSurfaceAlbedo, microRelief, resolvedOpticalChannels, waterWeight);
        solidRadiance = evaluateDielectricSolidSurfaceRadiance(
            solidSurfaceAlbedo, microRelief.perturbedNormalUnit, solidMacroNormal, viewDirectionUnit,
            resolvedOpticalChannels, microRelief.unresolvedNormalVariance, microRelief.snowCrystalSparkle,
            diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
            directMoonIrradianceOverPi, flashlightSample, 1.0,
            saturate((1.0 - 0.65 * roofOcclusion) * screenSpaceAmbientOcclusion), 1.0, false, 0.0);
    }
    return magmaShading.blendWeight > 0.0
        ? lerp(solidRadiance, magmaShading.reflectedRadianceRgb, magmaShading.blendWeight)
        : solidRadiance;
}
