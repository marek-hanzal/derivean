// Secondary-layer Height-Blend and grazing-angle Toksvig/Mikkelsen normal antialiasing helpers shared by
// DeferredTerrainMatterShading.slang, EvaluateVirtualTerrainMaterialCore.slang, and SampleVirtualTerrainTexture.slang
// (strictly <= 160 lines).
#pragma once

#include "surface-matter/SurfaceMatterClassTable.slang"
#include "visibility-buffer/DeferredTerrainStreamingTriplanarPbr.slang"

float evaluateOpticalRowBedrockIndicator(SurfaceMatterOpticalRow opticalRow) {
    return 1.0 - smoothstep(0.0, 0.12,
                            max(opticalRow.cryosphereCoverFlag,
                                max(opticalRow.granularClastAffinity, opticalRow.organicCoverAffinity)));
}

// Applies grazing-view & raking-sun Toksvig normal antialiasing to a pre-projected world tangent slope gradient.
void applyGrazingAntialiasedTangentGradientPerturbation(
    float3 rawTangentGradient, float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float isotropicFootprintMeters, out float3 perturbedNormalUnitOut, out float grazingNormalVarianceOut
) {
    const float rawTangentMagnitude = length(rawTangentGradient);
    const float viewCosineMagnitude = abs(dot(surfaceNormalUnit, viewDirectionUnit));
    const float solarCosinePositive = saturate(dot(surfaceNormalUnit, sunDirectionUnit));
    const float grazingViewRetention = smoothstep(0.06, 0.42, viewCosineMagnitude);
    const float grazingSolarRetention = smoothstep(0.05, 0.45, solarCosinePositive);
    const float subPixelFootprintWeight = smoothstep(0.012, 0.045, isotropicFootprintMeters);
    const float angularRetention =
        grazingViewRetention * lerp(1.0, lerp(0.65, 1.0, grazingSolarRetention), subPixelFootprintWeight);
    const float grazingNormalScale =
        lerp(lerp(0.76, 0.56, subPixelFootprintWeight), lerp(1.00, 0.98, subPixelFootprintWeight), angularRetention);
    const float maximumTangentSlope =
        lerp(lerp(0.46, 0.38, subPixelFootprintWeight), lerp(0.74, 0.80, subPixelFootprintWeight), angularRetention);
    const float clampedTangentMagnitude = min(rawTangentMagnitude * grazingNormalScale, maximumTangentSlope);
    const float suppressedSlopeDelta = max(rawTangentMagnitude - clampedTangentMagnitude, 0.0);
    grazingNormalVarianceOut = saturate(suppressedSlopeDelta * suppressedSlopeDelta * 0.40);
    const float3 boundedTangentGradient = rawTangentMagnitude > 1.0e-5
        ? (rawTangentGradient * (clampedTangentMagnitude / rawTangentMagnitude))
        : float3(0.0, 0.0, 0.0);

    float3 perturbedNormalUnit = normalize(surfaceNormalUnit - boundedTangentGradient);
    const float normalDotView = dot(perturbedNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.04) {
        perturbedNormalUnit = normalize(perturbedNormalUnit + viewDirectionUnit * (0.04 - normalDotView));
    }
    perturbedNormalUnitOut = perturbedNormalUnit;
}

// Projects chart-space height gradients into world-space perturbed normals with grazing-view & raking-sun Toksvig AA.
void applyGrazingAntialiasedNormalPerturbation(
    float3 combinedChartHeightGradient, float3 eastTangentUnit, float3 radialUpUnit, float3 southTangentUnit,
    float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float wetNormalFlattening,
    float isotropicFootprintMeters, out float3 perturbedNormalUnitOut, out float grazingNormalVarianceOut
) {
    const float3 worldHeightGradient =
        combinedChartHeightGradient.x * eastTangentUnit +
        combinedChartHeightGradient.y * radialUpUnit +
        combinedChartHeightGradient.z * southTangentUnit;
    const float3 rawTangentGradient =
        (worldHeightGradient - surfaceNormalUnit * dot(worldHeightGradient, surfaceNormalUnit)) * wetNormalFlattening;
    applyGrazingAntialiasedTangentGradientPerturbation(
        rawTangentGradient, surfaceNormalUnit, viewDirectionUnit, sunDirectionUnit, isotropicFootprintMeters,
        perturbedNormalUnitOut, grazingNormalVarianceOut);
}

// Evaluates and height-blends a cached secondary procedural PBR material layer onto the active primary state
// uniformly across all 28 matter classes (zero per-material branches).
void blendCachedProceduralSecondaryMatterSample(
    ProceduralPbrCacheUniforms cacheUniforms, Sampler2DArray<half4> albedoHeightArray,
    Sampler2DArray<half4> normalRoughnessOcclusionArray, uint clampedPrimaryClass, uint clampedSecondaryClass,
    float secondaryMatterBlend, float4 primarySlotMetadata, float4 primaryOpticsMetadata, float4 primaryTintMetadata,
    SurfaceMatterOpticalRow primaryOpticalRow, SurfaceMatterOpticalRow secondaryOpticalRow,
    float3 inputLinearAlbedoRgb, float inputRoughness, float3 materialCoordinatesMeters,
    float stratigraphicHeightMeters, float stratigraphicDipExposure, float3 surfaceNormalChartUnit,
    float horizontalFootprintMeters, float verticalFootprintMeters, float isotropicFootprintMeters,
    float grazingAnisotropyScale, float fractureProximity, float analyticalScaledCurvature,
    float primaryMicroHeight, inout float3 baseLinearAlbedoRgbInOut, inout float baseInputRoughnessInOut,
    inout float3 relativeAlbedoScaleInOut, inout float3 chartSpaceHeightGradientInOut,
    inout float microHeightInOut, inout float bakedRoughnessInOut, inout float cavityAmbientOcclusionInOut,
    inout float porosityInOut, inout float reliefAmplitudeInOut, inout float velvetScatterWeightInOut,
    inout float crystalSparkleStrengthInOut, inout float recipeBaseRoughnessInOut,
    inout float snowIceCoverInOut, inout float bedrockWeightInOut, inout float resolvedMetallicInOut
) {
    const float4 secondarySlotMetadata = cacheUniforms.matterClassSlotAndScale[clampedSecondaryClass];
    if (secondaryMatterBlend <= 0.035 || clampedSecondaryClass == clampedPrimaryClass || secondarySlotMetadata.x < 0.0) {
        return;
    }
    const float4 secondaryOpticsMetadata = cacheUniforms.matterClassOpticalModulation[clampedSecondaryClass];
    const float4 secondaryTintMetadata = cacheUniforms.matterClassMineralogyReferenceTint[clampedSecondaryClass];
    const float4 secondarySamplingControls = cacheUniforms.matterClassSamplingControls[clampedSecondaryClass];
    const bool useSecondaryStochasticTiling = (secondaryMatterBlend >= 0.25 && secondaryMatterBlend <= 0.75);
#if defined(DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE) && !defined(DERIVEAN_DEFERRED_TILE_FULL_TRIPLANAR)
    const TriplanarProceduralPbrSample secondarySample = sampleCachedProceduralPbrHorizontalPlane(
        albedoHeightArray, normalRoughnessOcclusionArray, secondarySlotMetadata.x, secondarySlotMetadata.y,
        secondarySlotMetadata.w, secondaryOpticsMetadata.x, secondaryTintMetadata.rgb, secondarySamplingControls,
        materialCoordinatesMeters.xz, horizontalFootprintMeters, isotropicFootprintMeters, grazingAnisotropyScale,
        useSecondaryStochasticTiling);
#elif defined(DERIVEAN_DEFERRED_TILE_FULL_TRIPLANAR)
    const TriplanarProceduralPbrSample secondarySample = sampleStreamingCachedProceduralPbrTriplanar(
        albedoHeightArray, normalRoughnessOcclusionArray, secondarySlotMetadata.x, secondarySlotMetadata.y,
        secondarySlotMetadata.w, secondaryOpticsMetadata.x, secondaryTintMetadata.rgb, secondarySamplingControls,
        materialCoordinatesMeters, stratigraphicHeightMeters, stratigraphicDipExposure, surfaceNormalChartUnit,
        horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters, grazingAnisotropyScale,
        useSecondaryStochasticTiling);
#else
    const TriplanarProceduralPbrSample secondarySample = sampleCachedProceduralPbrTriplanar(
        albedoHeightArray, normalRoughnessOcclusionArray, secondarySlotMetadata.x, secondarySlotMetadata.y,
        secondarySlotMetadata.w, secondaryOpticsMetadata.x, secondaryTintMetadata.rgb, secondarySamplingControls,
        materialCoordinatesMeters, stratigraphicHeightMeters, stratigraphicDipExposure, surfaceNormalChartUnit,
        horizontalFootprintMeters, verticalFootprintMeters, isotropicFootprintMeters, grazingAnisotropyScale,
        useSecondaryStochasticTiling);
#endif
    const float heightBlendContrast = lerp(primaryOpticsMetadata.y, secondaryOpticsMetadata.y, 0.5);
    const float secondaryWeight = computeHeightBlendSecondaryWeight(
        primaryMicroHeight, secondarySample.microHeight, secondaryMatterBlend, heightBlendContrast,
        saturate(1.0 - primarySlotMetadata.z), saturate(1.0 - secondarySlotMetadata.z), fractureProximity,
        analyticalScaledCurvature, isotropicFootprintMeters);

    const float primaryBedrockIndicator = evaluateOpticalRowBedrockIndicator(primaryOpticalRow);
    const float secondaryBedrockIndicator = evaluateOpticalRowBedrockIndicator(secondaryOpticalRow);
    float3 primaryEndpointAlbedo = inputLinearAlbedoRgb;
    float3 secondaryEndpointAlbedo = inputLinearAlbedoRgb;
    float primaryEndpointRoughness = inputRoughness;
    float secondaryEndpointRoughness = inputRoughness;
    reconstructHeightBlendMaterialEndpoints(
        inputLinearAlbedoRgb, inputRoughness, primaryTintMetadata.rgb, secondaryTintMetadata.rgb,
        primaryTintMetadata.w, secondaryTintMetadata.w, primaryBedrockIndicator, secondaryBedrockIndicator,
        secondaryMatterBlend, primaryEndpointAlbedo, secondaryEndpointAlbedo, primaryEndpointRoughness,
        secondaryEndpointRoughness);

    baseLinearAlbedoRgbInOut = lerp(primaryEndpointAlbedo, secondaryEndpointAlbedo, secondaryWeight);
    baseInputRoughnessInOut = lerp(primaryEndpointRoughness, secondaryEndpointRoughness, secondaryWeight);
    relativeAlbedoScaleInOut =
        lerp(relativeAlbedoScaleInOut, secondarySample.relativeMineralAlbedoScale, secondaryWeight);
    chartSpaceHeightGradientInOut =
        lerp(chartSpaceHeightGradientInOut, secondarySample.chartSpaceHeightGradient, secondaryWeight);
    microHeightInOut = lerp(microHeightInOut, secondarySample.microHeight, secondaryWeight);
    bakedRoughnessInOut = lerp(bakedRoughnessInOut, secondarySample.bakedRoughness, secondaryWeight);
    cavityAmbientOcclusionInOut =
        lerp(cavityAmbientOcclusionInOut, secondarySample.cavityAmbientOcclusion, secondaryWeight);
    porosityInOut = lerp(porosityInOut, secondarySlotMetadata.z, secondaryWeight);
    reliefAmplitudeInOut = lerp(reliefAmplitudeInOut, secondarySlotMetadata.w, secondaryWeight);
    velvetScatterWeightInOut = lerp(velvetScatterWeightInOut, secondaryOpticsMetadata.z, secondaryWeight);
    crystalSparkleStrengthInOut = lerp(crystalSparkleStrengthInOut, secondaryOpticsMetadata.w, secondaryWeight);
    recipeBaseRoughnessInOut = lerp(recipeBaseRoughnessInOut, secondaryTintMetadata.w, secondaryWeight);
    snowIceCoverInOut =
        saturate(lerp(primaryOpticalRow.cryosphereCoverFlag, secondaryOpticalRow.cryosphereCoverFlag, secondaryWeight));
    bedrockWeightInOut = saturate(lerp(primaryBedrockIndicator, secondaryBedrockIndicator, secondaryWeight));
    resolvedMetallicInOut = lerp(primaryOpticalRow.metallic, secondaryOpticalRow.metallic, secondaryWeight);
}
