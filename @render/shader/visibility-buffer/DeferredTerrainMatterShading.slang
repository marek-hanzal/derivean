// Cohesive deferred solid-matter terrain PBR shading (294 lines): hardware-mipmapped 8x-anisotropic Toksvig tiles from
// ProceduralPbrTextureCache with crevice-first micro-relief Height-Blend, Rest Areas detail modulation, curvature-driven
// edge micro-bevel, and porosity-driven Lekner & Dorf (1988) wetness (analytical fallback if cache slots are unbaked).
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "surface-matter/SurfaceMatterClassTable.slang"
#include "planet-surface/SurfaceProceduralWeathering.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "procedural-pbr-cache/ProceduralPbrTriplanarSampling.slang"
#include "visibility-buffer/DeferredBandBReliefPom.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

VolumetricMatterShadingResult evaluateCachedProceduralTerrainMatterShading(
    ResolvedTerrainMatterInputs input, uint primaryMatterClass, uint secondaryMatterClass, float secondaryMatterBlend,
    float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, float screenSpaceOcclusion, uint4 surfaceGrid, float4 weatheringAndHazeParameters
) {
    const uint clampedPrimaryClass = min(primaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const uint clampedSecondaryClass = min(secondaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const float4 primarySlotMetadata = proceduralPbrCacheUniforms.matterClassSlotAndScale[clampedPrimaryClass];
    const float4 primaryOpticsMetadata = proceduralPbrCacheUniforms.matterClassOpticalModulation[clampedPrimaryClass];
    const float4 primaryTintMetadata = proceduralPbrCacheUniforms.matterClassMineralogyReferenceTint[clampedPrimaryClass];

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

    const float4 secondarySlotMetadata = proceduralPbrCacheUniforms.matterClassSlotAndScale[clampedSecondaryClass];
    if (secondaryMatterBlend > 0.005 && clampedSecondaryClass != clampedPrimaryClass && secondarySlotMetadata.x >= 0.0) {
        const float4 secondaryOpticsMetadata =
            proceduralPbrCacheUniforms.matterClassOpticalModulation[clampedSecondaryClass];
        const float4 secondaryTintMetadata =
            proceduralPbrCacheUniforms.matterClassMineralogyReferenceTint[clampedSecondaryClass];
        const TriplanarProceduralPbrSample secondarySample = sampleCachedProceduralPbrTriplanar(
            proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray, secondarySlotMetadata.x,
            secondarySlotMetadata.y, secondarySlotMetadata.w, secondaryOpticsMetadata.x, secondaryTintMetadata.rgb,
            input.materialCoordinatesMeters, input.stratigraphicHeightMeters, input.stratigraphicDipExposure,
            surfaceNormalChartUnit, horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters,
            grazingAnisotropyScale);
        const float heightBlendContrast = lerp(primaryOpticsMetadata.y, secondaryOpticsMetadata.y, 0.5);
        const float primaryHardnessProxy = saturate(1.0 - primarySlotMetadata.z);
        const float secondaryHardnessProxy = saturate(1.0 - secondarySlotMetadata.z);
        const float secondaryWeight = computeHeightBlendSecondaryWeight(
            primarySample.microHeight, secondarySample.microHeight, secondaryMatterBlend, heightBlendContrast,
            primaryHardnessProxy, secondaryHardnessProxy, input.fractureProximity, input.analyticalScaledCurvature,
            isotropicFootprintMeters);

        const SurfaceMatterOpticalRow primaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedPrimaryClass);
        const SurfaceMatterOpticalRow secondaryOpticalRow = lookupSurfaceMatterOpticalRow(clampedSecondaryClass);
        const float primaryBedrockIndicator =
            1.0 - smoothstep(0.0, 0.12,
                             max(primaryOpticalRow.cryosphereCoverFlag,
                                 max(primaryOpticalRow.granularClastAffinity, primaryOpticalRow.organicCoverAffinity)));
        const float secondaryBedrockIndicator =
            1.0 - smoothstep(0.0, 0.12,
                             max(secondaryOpticalRow.cryosphereCoverFlag,
                                 max(secondaryOpticalRow.granularClastAffinity, secondaryOpticalRow.organicCoverAffinity)));

        float3 primaryEndpointAlbedo = input.linearAlbedoRgb;
        float3 secondaryEndpointAlbedo = input.linearAlbedoRgb;
        float primaryEndpointRoughness = input.roughness;
        float secondaryEndpointRoughness = input.roughness;
        reconstructHeightBlendMaterialEndpoints(
            input.linearAlbedoRgb, input.roughness, primaryTintMetadata.rgb, secondaryTintMetadata.rgb,
            primaryTintMetadata.w, secondaryTintMetadata.w, primaryBedrockIndicator, secondaryBedrockIndicator,
            secondaryMatterBlend, primaryEndpointAlbedo, secondaryEndpointAlbedo, primaryEndpointRoughness,
            secondaryEndpointRoughness);

        baseLinearAlbedoRgb = lerp(primaryEndpointAlbedo, secondaryEndpointAlbedo, secondaryWeight);
        baseInputRoughness = lerp(primaryEndpointRoughness, secondaryEndpointRoughness, secondaryWeight);
        relativeAlbedoScale = lerp(relativeAlbedoScale, secondarySample.relativeMineralAlbedoScale, secondaryWeight);
        chartSpaceHeightGradient =
            lerp(chartSpaceHeightGradient, secondarySample.chartSpaceHeightGradient, secondaryWeight);
        microHeight = lerp(microHeight, secondarySample.microHeight, secondaryWeight);
        bakedRoughness = lerp(bakedRoughness, secondarySample.bakedRoughness, secondaryWeight);
        cavityAmbientOcclusion = lerp(cavityAmbientOcclusion, secondarySample.cavityAmbientOcclusion, secondaryWeight);
        porosity = lerp(porosity, secondarySlotMetadata.z, secondaryWeight);
        reliefAmplitude = lerp(reliefAmplitude, secondarySlotMetadata.w, secondaryWeight);
        velvetScatterWeight = lerp(velvetScatterWeight, secondaryOpticsMetadata.z, secondaryWeight);
        crystalSparkleStrength = lerp(crystalSparkleStrength, secondaryOpticsMetadata.w, secondaryWeight);
        recipeBaseRoughness = lerp(recipeBaseRoughness, secondaryTintMetadata.w, secondaryWeight);
        snowIceCover =
            saturate(lerp(primaryOpticalRow.cryosphereCoverFlag, secondaryOpticalRow.cryosphereCoverFlag, secondaryWeight));
        bedrockWeight = saturate(lerp(primaryBedrockIndicator, secondaryBedrockIndicator, secondaryWeight));
    }

    const float rawUpwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    const float restAreaDetailActivity = evaluateRestAreaDetailActivity(
        input.materialCoordinatesMeters, surfaceGrid, input.waterContactProximity, saturate(rawUpwardCosine),
        snowIceCover);
    const float3 modulatedRelativeAlbedoScale =
        lerp(float3(1.0, 1.0, 1.0), relativeAlbedoScale, clamp(restAreaDetailActivity, 0.38, 1.15));
    float3 shadedAlbedo = clamp(baseLinearAlbedoRgb * modulatedRelativeAlbedoScale, float3(0.0015), float3(0.96));
    // Preserve authoritative per-pixel roughness while adding micro-grain contrast and Toksvig mip-chain widening.
    const float toksvigAndGrainRoughnessDelta =
        clamp((bakedRoughness - recipeBaseRoughness) * lerp(0.65, 1.05, saturate(restAreaDetailActivity)), -0.14, 0.35);
    const float restAreaCalmSmoothing = (1.0 - saturate(restAreaDetailActivity)) * 0.032 * (1.0 - snowIceCover);
    float resolvedRoughness =
        clamp(baseInputRoughness + toksvigAndGrainRoughnessDelta - restAreaCalmSmoothing, 0.10, 0.97);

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
        saturate(cavityAmbientOcclusion * min(saturate(input.bakedVolumetricOcclusion), screenSpaceOcclusion));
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

    // Mikkelsen (2010, 2020) surface-gradient projection modulated by Rest Areas, weathered edge micro-bevel, and
    // Nyquist-gated macro landscape micro-topography gradient (eliminates flat Band B/C valley triangles).
    const float3 combinedChartHeightGradient =
        chartSpaceHeightGradient * (restAreaDetailActivity * weathering.edgeBevelNormalSoftening) +
        weathering.macroChartHeightGradient;
    const float3 worldHeightGradient =
        combinedChartHeightGradient.x * eastTangentUnit +
        combinedChartHeightGradient.y * radialUpUnit +
        combinedChartHeightGradient.z * southTangentUnit;
    const float3 rawTangentGradient =
        (worldHeightGradient - surfaceNormalUnit * dot(worldHeightGradient, surfaceNormalUnit)) * wetNormalFlattening;
    const float rawTangentMagnitude = length(rawTangentGradient);
    // Physical grazing-view & raking-sun micro-normal antialiasing (Toksvig 2005; Mikkelsen 2020; docs/credits.md):
    // keep close head-on rock (< ~6 m) at full crispness while smoothly folding unresolved grazing/terminator normal
    // variance into GGX roughness at mid/far footprints where micro-facets compress near Nyquist across max(N.L, 0).
    const float viewCosineMagnitude = abs(dot(surfaceNormalUnit, viewDirectionUnit));
    const float solarCosinePositive = saturate(dot(surfaceNormalUnit, sunDirectionUnit));
    const float grazingViewRetention = smoothstep(0.14, 0.88, viewCosineMagnitude);
    const float grazingSolarRetention = smoothstep(0.08, 0.62, solarCosinePositive);
    const float subPixelFootprintWeight = smoothstep(0.004, 0.014, isotropicFootprintMeters);
    const float angularRetention = grazingViewRetention * lerp(1.0, lerp(0.45, 1.0, grazingSolarRetention), subPixelFootprintWeight);
    const float grazingNormalScale = lerp(lerp(0.68, 0.22, subPixelFootprintWeight), lerp(1.0, 0.82, subPixelFootprintWeight), angularRetention);
    const float maximumTangentSlope = lerp(lerp(0.36, 0.16, subPixelFootprintWeight), lerp(0.50, 0.40, subPixelFootprintWeight), angularRetention);
    const float clampedTangentMagnitude = min(rawTangentMagnitude * grazingNormalScale, maximumTangentSlope);
    const float suppressedSlopeDelta = max(rawTangentMagnitude - clampedTangentMagnitude, 0.0);
    const float grazingNormalVariance = saturate(suppressedSlopeDelta * suppressedSlopeDelta * 0.40);
    const float3 boundedTangentGradient = rawTangentMagnitude > 1.0e-5
        ? (rawTangentGradient * (clampedTangentMagnitude / rawTangentMagnitude))
        : float3(0.0, 0.0, 0.0);

    float3 perturbedNormalUnit = normalize(surfaceNormalUnit - boundedTangentGradient);
    const float normalDotView = dot(perturbedNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.04) {
        perturbedNormalUnit = normalize(perturbedNormalUnit + viewDirectionUnit * (0.04 - normalDotView));
    }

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
    // Toksvig sub-pixel mip normal variance is baked into bakedRoughness; add residual grazing-angle slope variance.
    result.unresolvedNormalVariance = grazingNormalVariance;
    result.snowCrystalSparkle = physicalMicroGlint;
    const float cavityDepthScale = saturate(0.35 + 0.65 * reliefAmplitude) * lerp(0.55, 1.05, saturate(restAreaDetailActivity));
    result.cavityAmbientOcclusion = clamp(lerp(1.0 - 0.16 * cavityDepthScale, 1.0, cavityAmbientOcclusion), 0.84, 1.0);
    result.directHeightMicroShadow = directHeightMicroShadow;
    result.vegetationVelvetWeight = velvetScatterWeight;
    return result;
}

VolumetricMatterShadingResult evaluateCachedOrProceduralTerrainMatterShading(
    ResolvedTerrainMatterInputs terrainInputs, uint packedMatterClasses, float3 effectiveSurfaceNormalUnit,
    float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float eyeDistanceMeters,
    float ambientOcclusion, uint4 surfaceGrid, float4 surfaceWeatheringAndValleyHazeParameters
) {
    const uint primaryMatterClass = packedMatterClasses & 0xFu;
    const uint secondaryMatterClass = (packedMatterClasses >> 4u) & 0xFu;
    const float secondaryMatterBlend = float((packedMatterClasses >> 8u) & 0xFFu) * (1.0 / 255.0);
    const bool cachedSlotReady =
        proceduralPbrCacheUniforms.cacheStatusAndCounts.x != 0u &&
        proceduralPbrCacheUniforms
            .matterClassSlotAndScale[min(primaryMatterClass, proceduralPbrMatterClassCount - 1u)]
            .x >= 0.0;
    return cachedSlotReady
        ? evaluateCachedProceduralTerrainMatterShading(
              terrainInputs, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend,
              effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters,
              ambientOcclusion, surfaceGrid, surfaceWeatheringAndValleyHazeParameters)
        : evaluateVolumetricMatterShading(
              terrainInputs, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
              eyeDistanceMeters, ambientOcclusion, surfaceGrid, surfaceWeatheringAndValleyHazeParameters);
}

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

    const VolumetricMatterShadingResult matterShading = evaluateCachedOrProceduralTerrainMatterShading(
        terrainInputs, sample.word1.z, effectiveSurfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
        eyeDistanceMeters, screenSpaceOcclusion, uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);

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
