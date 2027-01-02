// Shared stateless view-independent terrain material core used identically by BakeVirtualTerrainPages.comp.slang
// and DeferredTerrainMatterShading.slang (analytic fallback), guaranteeing 100% data-driven parity with zero clones
// and zero hardcoded per-material branches (strictly <= 250 lines).
#pragma once

#include "planet-surface/SurfaceProceduralWeathering.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "visibility-buffer/DeferredTerrainMatterBlendHelpers.slang"

struct BakedProceduralTerrainMaterialCore {
    float3 linearAlbedoRgb;
    float perceptualRoughness;
    float3 combinedChartHeightGradient;
    float3 rawChartHeightGradient;
    float wetNormalFlattening;
    float microHeight;
    float rawCavityAmbientOcclusion;
    float resolvedCavityAmbientOcclusion;
    float effectiveFilmWetness;
    float reliefAmplitude;
    float restAreaDetailActivity;
    float crystalSparkleStrength;
    float bedrockWeight;
    float snowIceCover;
    float vegetationVelvetWeight;
    float metallic;
};

// Deterministic canonical tangent basis for any upward-sloped chart normal (identical across SVT page bake and lookup).
void buildCanonicalChartNormalTangentBasis(float3 surfaceNormalChartUnit, out float3 tangentChartUnitOut,
                                           out float3 bitangentChartUnitOut) {
    const float3 projectedEast = float3(1.0, 0.0, 0.0) - surfaceNormalChartUnit * surfaceNormalChartUnit.x;
    const float projectedLength = length(projectedEast);
    tangentChartUnitOut = projectedLength > 1.0e-5 ? (projectedEast / projectedLength) : float3(0.0, 0.0, 1.0);
    bitangentChartUnitOut = normalize(cross(tangentChartUnitOut, surfaceNormalChartUnit));
}

// Evaluates the full data-driven ProceduralPbrTextureCache triplanar Height-Blend + Rest Area modulation +
// porosity-driven Lekner-Dorf wetness + procedural weathering stack without view/sun dependencies.
BakedProceduralTerrainMaterialCore evaluateProceduralTerrainMaterialCore(
    ProceduralPbrCacheUniforms cacheUniforms, Sampler2DArray<half4> albedoHeightArray,
    Sampler2DArray<half4> normalRoughnessOcclusionArray, ResolvedTerrainMatterInputs input, uint primaryMatterClass,
    uint secondaryMatterClass, float secondaryMatterBlend, float3 surfaceNormalUnit, float3 radialUpUnit,
    float3 surfaceNormalChartUnit, float grazingAnisotropyScale, float ambientOcclusion, uint4 surfaceGrid,
    float4 weatheringAndHazeParameters
) {
    const uint clampedPrimaryClass = min(primaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const uint clampedSecondaryClass = min(secondaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const float4 primarySlotMetadata = cacheUniforms.matterClassSlotAndScale[clampedPrimaryClass];
    const float4 primaryOpticsMetadata = cacheUniforms.matterClassOpticalModulation[clampedPrimaryClass];
    const float4 primaryTintMetadata = cacheUniforms.matterClassMineralogyReferenceTint[clampedPrimaryClass];
    const float4 primarySamplingControls = cacheUniforms.matterClassSamplingControls[clampedPrimaryClass];
    const SurfaceMatterOpticalRow primaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedPrimaryClass);
    const SurfaceMatterOpticalRow secondaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedSecondaryClass);

    const float horizontalFootprintMeters = max(input.horizontalFootprintMeters, 1.0e-3);
    const float verticalFootprintMeters = max(input.verticalFootprintMeters, 1.0e-3);
    const float isotropicFootprintMeters = max(input.isotropicFootprintMeters, 1.0e-3);
    const TriplanarProceduralPbrSample primarySample = sampleCachedProceduralPbrTriplanar(
        albedoHeightArray, normalRoughnessOcclusionArray, primarySlotMetadata.x, primarySlotMetadata.y,
        primarySlotMetadata.w, primaryOpticsMetadata.x, primaryTintMetadata.rgb, primarySamplingControls,
        input.materialCoordinatesMeters, input.stratigraphicHeightMeters, input.stratigraphicDipExposure,
        surfaceNormalChartUnit, horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters,
        grazingAnisotropyScale);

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
        cacheUniforms, albedoHeightArray, normalRoughnessOcclusionArray, clampedPrimaryClass, clampedSecondaryClass,
        secondaryMatterBlend, primarySlotMetadata, primaryOpticsMetadata, primaryTintMetadata, primaryOpticalRow,
        secondaryOpticalRow, input.linearAlbedoRgb, input.roughness, input.materialCoordinatesMeters,
        input.stratigraphicHeightMeters, input.stratigraphicDipExposure, surfaceNormalChartUnit,
        horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters, grazingAnisotropyScale,
        input.fractureProximity, input.analyticalScaledCurvature, primarySample.microHeight, baseLinearAlbedoRgb,
        baseInputRoughness, relativeAlbedoScale, chartSpaceHeightGradient, microHeight, bakedRoughness,
        cavityAmbientOcclusion, porosity, reliefAmplitude, velvetScatterWeight, crystalSparkleStrength,
        recipeBaseRoughness, snowIceCover, bedrockWeight, resolvedMetallic);

    const float rawUpwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    const half restAreaDetailActivityHalf = half(evaluateRestAreaDetailActivity(
        input.materialCoordinatesMeters, surfaceGrid, input.waterContactProximity, saturate(rawUpwardCosine),
        snowIceCover));
    const float restAreaDetailActivity = float(restAreaDetailActivityHalf);
    const half3 modulatedRelativeAlbedoScale = lerp(
        half3(1.0h, 1.0h, 1.0h), half3(clamp(relativeAlbedoScale, float3(0.25), float3(2.0))),
        clamp(restAreaDetailActivityHalf, half(0.38h), half(1.15h)));
    float3 shadedAlbedo = float3(clamp(
        half3(saturate(baseLinearAlbedoRgb)) * modulatedRelativeAlbedoScale,
        half3(0.0015h, 0.0015h, 0.0015h), half3(0.96h, 0.96h, 0.96h)));
    const half toksvigAndGrainRoughnessDelta = clamp(
        half(bakedRoughness - recipeBaseRoughness) * lerp(half(0.65h), half(1.05h), saturate(restAreaDetailActivityHalf)),
        half(-0.08h), half(0.35h));
    const half baseInputRoughnessHalf = half(clamp(baseInputRoughness, 0.08, 0.98));
    const half matteDryFloor =
        (baseInputRoughnessHalf >= half(0.78h) && resolvedMetallic < 0.15)
            ? max(baseInputRoughnessHalf - half(0.04h), half(0.78h))
            : half(0.10h);
    float resolvedRoughness = float(clamp(baseInputRoughnessHalf + toksvigAndGrainRoughnessDelta, matteDryFloor, half(0.97h)));

    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0
        : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    float effectiveFilmWetness = 0.0;
    float wetNormalFlattening = 1.0;
    const float bakedMoistureFraction = cacheUniforms.regionalMoistureAndReserved.x * (1.0 - snowIceCover);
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

    const float cavityDepthScale =
        saturate(0.35 + 0.65 * reliefAmplitude) * lerp(0.55, 1.05, saturate(restAreaDetailActivity));

    BakedProceduralTerrainMaterialCore result;
    result.linearAlbedoRgb = min(shadedAlbedo, float3(0.98, 0.98, 0.98));
    result.perceptualRoughness = resolvedRoughness;
    result.combinedChartHeightGradient =
        chartSpaceHeightGradient * (restAreaDetailActivity * weathering.edgeBevelNormalSoftening) +
        weathering.macroChartHeightGradient;
    result.rawChartHeightGradient = chartSpaceHeightGradient;
    result.wetNormalFlattening = wetNormalFlattening;
    result.microHeight = microHeight;
    result.rawCavityAmbientOcclusion = cavityAmbientOcclusion;
    result.resolvedCavityAmbientOcclusion =
        clamp(lerp(1.0 - 0.16 * cavityDepthScale, 1.0, cavityAmbientOcclusion), 0.84, 1.0);
    result.effectiveFilmWetness = effectiveFilmWetness;
    result.reliefAmplitude = reliefAmplitude;
    result.restAreaDetailActivity = restAreaDetailActivity;
    result.crystalSparkleStrength = crystalSparkleStrength;
    result.bedrockWeight = bedrockWeight;
    result.snowIceCover = snowIceCover;
    result.vegetationVelvetWeight = velvetScatterWeight;
    result.metallic = saturate(resolvedMetallic * (1.0 - snowIceCover) * (1.0 - velvetScatterWeight));
    return result;
}
