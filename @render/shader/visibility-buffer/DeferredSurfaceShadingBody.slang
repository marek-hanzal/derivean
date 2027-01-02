// Cohesive Deferred Surface Shading Body (573 lines): single shared fragment entry point across Fullscreen
// Clay/FastFroxel/Full and 32x32 TBDR SIMD-classified tile-binned FastVirtualTerrain/FastDrySingle/FastDryDual/
// FastWetSingle/FastDryTriplanar/General/Clay PSOs, stacking Sparse Virtual Terrain Texturing (#732), Virtual Shadow
// Maps, Visibility Bitmask AO & 1-bounce micro-bounce (#810), aurora/airglow directional GI (#736), native fp16 wave
// math & octahedral normals (#820), and uniform-control-flow wave tile classification (#707) with exact bit-consistent
// radiance and reversed-Z export.
#pragma once

#include "aurora-airglow/AuroraAirglowUniforms.slang"
#include "contact-shadows/ContactShadowsCommon.slang"
#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"
#include "sparse-sdf/SparseSdfSharedTypes.slang"
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"
#if defined(DERIVEAN_DEFERRED_CLAY_ONLY) || defined(DERIVEAN_DEFERRED_TILE_VIRTUAL_TERRAIN_ONLY)
#include "planet-surface/SurfaceDielectricShading.slang"
#else
#include "visibility-buffer/DeferredSurfaceChannelShading.slang"
#endif
#include "visibility-buffer/DeferredSurfaceLightingSetup.slang"
#include "visibility-buffer/WaveTileClassificationCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<ProceduralPbrCacheUniforms> proceduralPbrCacheUniforms : register(b2, space3);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowMapUniforms : register(b3, space3);
ByteAddressBuffer visibilityDepthBuffer : register(t16, space2);
ByteAddressBuffer resolvedSurfaceBuffer : register(t17, space2);
ByteAddressBuffer sparseSdfGridStateBuffer : register(t18, space2);
ByteAddressBuffer virtualShadowPageTableBuffer : register(t19, space2);
ByteAddressBuffer virtualTerrainStateBuffer : register(t20, space2);
ByteAddressBuffer virtualTerrainPageTableBuffer : register(t21, space2);
ByteAddressBuffer auroraAmbientIrradianceBuffer : register(t22, space2);
VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer : register(t23, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 3)]] ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
[[vk::binding(2, 3)]] ConstantBuffer<ProceduralPbrCacheUniforms> proceduralPbrCacheUniforms;
[[vk::binding(3, 3)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowMapUniforms;
[[vk::binding(16, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(17, 2)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(18, 2)]] StructuredBuffer<SparseSdfGridUniforms> sparseSdfGridStateBuffer;
[[vk::binding(19, 2)]] StructuredBuffer<uint> virtualShadowPageTableBuffer;
[[vk::binding(20, 2)]] StructuredBuffer<VirtualTerrainTexturingUniforms> virtualTerrainStateBuffer;
[[vk::binding(21, 2)]] StructuredBuffer<uint> virtualTerrainPageTableBuffer;
[[vk::binding(22, 2)]] StructuredBuffer<float4> auroraAmbientIrradianceBuffer;
[[vk::binding(23, 2)]] VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer;
#endif

#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
[[vk::binding(3, 2)]] Sampler3D<half4> volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D<half4> volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
#endif

[[vk::binding(5, 2)]] Sampler3D<half4> aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D<half4> aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D<half4> atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray<half4> proceduralPbrAlbedoHeightArray : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2DArray<half4> proceduralPbrNormalRoughnessOcclusionArray : register(t9, space2) : register(s9, space2);
[[vk::binding(10, 2)]] Sampler2D virtualShadowPhysicalAtlasTexture : register(t10, space2) : register(s10, space2);
[[vk::binding(11, 2)]] Sampler2D<half4> contactShadowBentNormalTexture : register(t11, space2) : register(s11, space2);
[[vk::binding(12, 2)]] Sampler2D<half4> visibilityBitmaskOcclusionTexture : register(t12, space2) : register(s12, space2);
[[vk::binding(13, 2)]] Sampler2D<half4> virtualTerrainAlbedoRoughnessAtlasTexture : register(t13, space2) : register(s13, space2);
[[vk::binding(14, 2)]] Sampler2D<half4> virtualTerrainNormalDetailAtlasTexture : register(t14, space2) : register(s14, space2);
[[vk::binding(15, 2)]] Sampler2D<half4> radianceCascadesIndirectIrradianceTexture : register(t15, space2) : register(s15, space2);

#if defined(DERIVEAN_DEFERRED_TILE_VIRTUAL_TERRAIN_ONLY)
#include "virtual-terrain-texturing/SampleVirtualTerrainTexture.slang"

// Ultra-low-VGPR primary-resident Sparse Virtual Terrain path (guaranteed full blendWeight == 1.0, primary page
// resident, and eyeDistanceMeters >= 60 m -> zero fallback loop, zero micro-glint, zero PBR/weathering).
float3 evaluateDeferredVirtualTerrainOnlyRadiance(
    ResolvedSurfaceSample sample, float3 materialCoordinatesMeters, float3 surfaceNormalUnit, float3 radialUpUnit,
    float3 viewDirectionUnit, DeferredSurfaceLightingContext lighting
) {
    const float4 atlasMetrics = loadVirtualTerrainAtlasMetricsAndActiveFlag(virtualTerrainStateBuffer);
    const float4 observerChartAndRange = loadVirtualTerrainObserverChartAndRange(virtualTerrainStateBuffer);
    const float2 horizontalAndVerticalFootprint = unpackHalf2Words(sample.word1.x);
    const float normalUpAbs = max(abs(dot(surfaceNormalUnit, radialUpUnit)), 0.18);
    const float normalHorizontalAbs = max(sqrt(max(1.0 - normalUpAbs * normalUpAbs, 0.0)), 0.18);
    const float isotropicFootprintMeters = clamp(
        horizontalAndVerticalFootprint.x < 63.5
            ? (horizontalAndVerticalFootprint.x * normalUpAbs)
            : (horizontalAndVerticalFootprint.y * normalHorizontalAbs),
        1.0e-3, 64.0);
    int2 primaryGlobalPage = int2(0, 0);
    float coarseCrossFadeWeight = 0.0;
    const int optimalLevel = max(
        resolveVirtualTerrainClipmapLevelFromBuffer(
            virtualTerrainStateBuffer, observerChartAndRange, materialCoordinatesMeters.xz, isotropicFootprintMeters,
            primaryGlobalPage, coarseCrossFadeWeight),
        0);
    const float levelZeroTexelMeters = max(observerChartAndRange.z, 1.0e-4);
    const float2 inverseAtlasExtentTexels = atlasMetrics.xy;
    const uint primarySlotIndex = computeVirtualTerrainSlotIndex(uint(optimalLevel), primaryGlobalPage);
    const uint primaryEntry = loadVirtualTerrainPageTableEntry(virtualTerrainPageTableBuffer, primarySlotIndex);
    const float inversePageMeters = computeVirtualTerrainLevelInversePageMeters(levelZeroTexelMeters, optimalLevel);
    const float2 localNormalized = materialCoordinatesMeters.xz * inversePageMeters - float2(primaryGlobalPage);
    const float2 atlasCoordinate = computeVirtualTerrainPhysicalAtlasCoordinate(
        primaryEntry & virtualTerrainPhysicalPageIndexMask, localNormalized, inverseAtlasExtentTexels);
    half4 packedAlbedoRoughness = virtualTerrainAlbedoRoughnessAtlasTexture.SampleLevel(atlasCoordinate, 0.0);
    half4 packedNormalDetail = virtualTerrainNormalDetailAtlasTexture.SampleLevel(atlasCoordinate, 0.0);
    if (coarseCrossFadeWeight > 0.01 && optimalLevel + 1 < int(virtualTerrainClipmapLevelCount)) {
        half4 coarseAlbedoRoughness = half4(0.0h, 0.0h, 0.0h, 0.0h);
        half4 coarseNormalDetail = half4(0.5h, 0.5h, 1.0h, 0.0h);
        if (trySampleVirtualTerrainAtlasLevel(virtualTerrainStateBuffer, virtualTerrainPageTableBuffer,
                                              virtualTerrainAlbedoRoughnessAtlasTexture,
                                              virtualTerrainNormalDetailAtlasTexture, levelZeroTexelMeters,
                                              inverseAtlasExtentTexels, optimalLevel + 1, materialCoordinatesMeters.xz,
                                              coarseAlbedoRoughness, coarseNormalDetail)) {
            const half crossFadeHalf = half(saturate(coarseCrossFadeWeight));
            packedAlbedoRoughness = lerp(packedAlbedoRoughness, coarseAlbedoRoughness, crossFadeHalf);
            packedNormalDetail = lerp(packedNormalDetail, coarseNormalDetail, crossFadeHalf);
        }
    }

    const VolumetricMatterShadingResult virtualTerrainResult = finalizeVirtualTerrainMaterialFromPackedSamples(
        packedAlbedoRoughness, packedNormalDetail, proceduralPbrCacheUniforms, sample, materialCoordinatesMeters,
        surfaceNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit, 64.0, isotropicFootprintMeters,
        uniforms.surfaceGrid, false);
    const float bakedVolumetricOcclusion = float((sample.word0.y >> 24u) & 0xFFu) * (1.0 / 255.0);
    const float combinedIndirectOcclusion = saturate(
        virtualTerrainResult.cavityAmbientOcclusion * min(saturate(bakedVolumetricOcclusion), lighting.ambientOcclusion));
    return evaluateDielectricSolidSurfaceRadiance(
        virtualTerrainResult.albedoRgb, virtualTerrainResult.perturbedNormalUnit, surfaceNormalUnit, viewDirectionUnit,
        virtualTerrainResult.resolvedOpticalChannels, virtualTerrainResult.unresolvedNormalVariance, 0.0,
        lighting.diffuseSkyAndBounceIrradiance, lighting.sunDirectionUnit, lighting.directSolarIrradianceOverPi,
        lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPi, lighting.flashlightSample,
        virtualTerrainResult.cavityAmbientOcclusion, combinedIndirectOcclusion,
        virtualTerrainResult.directHeightMicroShadow, true, virtualTerrainResult.vegetationVelvetWeight,
        virtualTerrainResult.metallic, lighting.screenSpaceMicroBounceIrradiance);
}
#elif !defined(DERIVEAN_DEFERRED_CLAY_ONLY)
// Fast horizontal PBR Bins 1..3 are guaranteed 100% SVT-miss by ClassifyDeferredShadingTiles.comp, while
// FastDryTriplanar (Bin 4), General (Bin 5), and Fullscreen PSOs keep SVT active for seamless steep/mixed blending.
#if !defined(DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE) || defined(DERIVEAN_DEFERRED_TILE_FULL_TRIPLANAR)
#define DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING 1
#endif
#include "visibility-buffer/DeferredTerrainMatterShading.slang"

float3 evaluateDeferredTerrainRadianceFromSurfaceState(
    DeferredTerrainSurfaceState surfaceState, float3 surfaceNormalUnit, float3 viewDirectionUnit,
    DeferredSurfaceLightingContext lighting
) {
    const float combinedIndirectOcclusion = saturate(
        surfaceState.matterShading.cavityAmbientOcclusion *
        min(saturate(surfaceState.bakedVolumetricOcclusion), lighting.ambientOcclusion));
    return evaluateDielectricSolidSurfaceRadiance(
        surfaceState.matterShading.albedoRgb, surfaceState.matterShading.perturbedNormalUnit, surfaceNormalUnit,
        viewDirectionUnit, surfaceState.matterShading.resolvedOpticalChannels,
        surfaceState.matterShading.unresolvedNormalVariance, surfaceState.matterShading.snowCrystalSparkle,
        lighting.diffuseSkyAndBounceIrradiance, lighting.sunDirectionUnit, lighting.directSolarIrradianceOverPi,
        lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPi, lighting.flashlightSample,
        surfaceState.matterShading.cavityAmbientOcclusion, combinedIndirectOcclusion,
        surfaceState.matterShading.directHeightMicroShadow, true, surfaceState.matterShading.vegetationVelvetWeight,
        surfaceState.matterShading.metallic, lighting.screenSpaceMicroBounceIrradiance);
}
#endif

struct DeferredFullscreenFragmentInput {
    float4 clipPosition : SV_Position;
    float3 eyeRelativeRay : TEXCOORD0;
    nointerpolation float2 nearAndFarPlanesMeters : TEXCOORD1;
    nointerpolation uint2 targetDimensions : TEXCOORD2;
#ifdef DERIVEAN_DEFERRED_TILE_QUAD_INPUT
    nointerpolation uint packedTileMetadata : TEXCOORD3;
    nointerpolation uint2 viewportOrigin : TEXCOORD4;
    nointerpolation uint2 tileCoordinate : TEXCOORD5;
#endif
};

struct DeferredSurfaceShadingOutput {
    half4 color : SV_Target;
#ifndef DERIVEAN_DEFERRED_COARSE_VRS_HALF_RES
    float depth : SV_Depth;
#endif
};

uint loadDeferredVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

ResolvedSurfaceSample loadDeferredResolvedSurfaceSample(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load<ResolvedSurfaceSample>(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex];
#endif
}

uint loadDeferredResolvedSurfaceWord(uint pixelLinearIndex, uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load(pixelLinearIndex * 32u + wordIndex * 4u);
#else
    if (wordIndex == 0u) {
        return resolvedSurfaceBuffer[pixelLinearIndex].word0.x;
    }
    if (wordIndex == 3u) {
        return resolvedSurfaceBuffer[pixelLinearIndex].word0.w;
    }
    return resolvedSurfaceBuffer[pixelLinearIndex].word1.z;
#endif
}

uint loadDeferredSparseSdfGridFlags() {
#ifdef DERIVEAN_DXIL
    // Byte offset of SparseSdfGridUniforms.clipmapDimensionsAndCounts.w = 6*16 + 9*16 + 12 = 252.
    return sparseSdfGridStateBuffer.Load(252u);
#else
    return sparseSdfGridStateBuffer[0u].clipmapDimensionsAndCounts.w;
#endif
}

float3 loadDeferredAuroraIrradianceLobe(uint lobeIndex) {
#ifdef DERIVEAN_DXIL
    return asfloat(auroraAmbientIrradianceBuffer.Load4(lobeIndex * 16u)).xyz;
#else
    return auroraAmbientIrradianceBuffer[lobeIndex].xyz;
#endif
}

float3 evaluateDeferredAuroraAmbientIrradiance(float3 bentAmbientNormalUnit) {
    if ((uniforms.regionalGeometry.x & 8u) == 0u ||
        uniforms.atmosphericOptics.stratosphericOzoneAndUpperAtmosphere.w <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }
    return evaluateAuroraAmbientIrradianceFromLobes(
        bentAmbientNormalUnit, loadDeferredAuroraIrradianceLobe(0u), loadDeferredAuroraIrradianceLobe(1u),
        loadDeferredAuroraIrradianceLobe(2u), loadDeferredAuroraIrradianceLobe(3u),
        loadDeferredAuroraIrradianceLobe(4u));
}

#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
half3 composeDeferredFastFroxelAtmosphereHalf(
    float3 reflectedRadiance, float3 emissionRadiance, float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters,
    float eyeDistanceMeters, float surfaceRadiusMeters, float planetRadiusMeters, float3 radialUpUnit,
    float2 screenPositionPixels, float atmospherePressureScale
) {
    const half3 maximumSafeHalf = half3(
        half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance));
    half3 surfaceRadianceHalf = min(
        clampLinearRadianceToSafeHalf3(reflectedRadiance) + clampLinearRadianceToSafeHalf3(emissionRadiance),
        maximumSafeHalf);
    if (atmospherePressureScale <= 0.0 || eyeDistanceMeters <= 1.0e-3) {
        return surfaceRadianceHalf;
    }
    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    float3 airInscatter = float3(0.0, 0.0, 0.0);
    sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
        aerialPerspectiveInscatterTexture, aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms,
        screenPositionPixels, eyeDistanceMeters, airTransmittance, airInscatter);
    composeLocalValleyHeightHaze(
        surfacePointMeters, surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x, planetRadiusMeters,
        atmospherePressureScale, uniforms.atmosphericOptics, uniforms.surfaceWeatheringAndValleyHazeParameters,
        airTransmittance, airInscatter, eyeDistanceMeters, surfaceRadiusMeters, radialUpUnit,
        uniforms.flashlightConeAndReferenceDistance.w, atmosphereLookupUniforms.normalizedAfterglowAndReserved.w,
        loadVolumetricBeerShadowTerrainBounceRadiance(volumetricBeerShadowBuffer),
        (uniforms.regionalGeometry.x & 16u) != 0u);
    const half3 airTransmittanceHalf = half3(saturate(airTransmittance));
    const half3 airInscatterHalf = clampLinearRadianceToSafeHalf3(airInscatter);
    return min(surfaceRadianceHalf * airTransmittanceHalf + airInscatterHalf, maximumSafeHalf);
}
#endif

[shader("fragment")]
DeferredSurfaceShadingOutput fragmentMain(DeferredFullscreenFragmentInput input) {
#ifdef DERIVEAN_DEFERRED_COARSE_VRS_HALF_RES
    const uint2 pixelCoordinate = input.viewportOrigin + uint2(floor(input.clipPosition.xy)) * 2u;
    const float2 shadingScreenPositionPixels = float2(pixelCoordinate) + float2(0.5, 0.5);
#else
    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    const float2 shadingScreenPositionPixels = input.clipPosition.xy;
#endif
    const bool pixelInBounds =
        pixelCoordinate.x < input.targetDimensions.x && pixelCoordinate.y < input.targetDimensions.y;
    const uint pixelLinearIndex = pixelInBounds ? (pixelCoordinate.y * input.targetDimensions.x + pixelCoordinate.x) : 0u;
    const uint depthBits = pixelInBounds ? loadDeferredVisibilityDepthBits(pixelLinearIndex) : 0u;

#ifdef DERIVEAN_DEFERRED_TILE_QUAD_INPUT
    const bool tileAllLanesValid = extractTileAllLanesValidFlag(input.packedTileMetadata);
    const bool hasDepth = tileAllLanesValid ? pixelInBounds : (pixelInBounds && depthBits != 0u);
#ifdef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
    const bool laneValidSurface = tileAllLanesValid
        ? pixelInBounds
        : (hasDepth &&
           unpackResolvedSampleChannelIdentifier(loadDeferredResolvedSurfaceWord(pixelLinearIndex, 3u)) !=
               visibilityChannelEmptySky);
#ifndef DERIVEAN_DEFERRED_TILE_VIRTUAL_TERRAIN_ONLY
    uint tileUniformPrimaryClass = extractTileUniformPrimaryMatterClass(input.packedTileMetadata);
    uint tileUniformSecondaryClass = extractTileUniformSecondaryMatterClass(input.packedTileMetadata);
    const bool tileHasCurvature = extractTileHasCurvatureFlag(input.packedTileMetadata);
    // Wave-uniform fallback when a 32x32 tile crosses a material boundary but each 8x4 SIMD wave is uniform.
#ifdef DERIVEAN_DEFERRED_TILE_DUAL_MATERIAL
    const bool needsWaveMatterUniformFallback =
        (tileUniformPrimaryClass >= surfaceMatterClassCount) || (tileUniformSecondaryClass >= surfaceMatterClassCount);
#else
    const bool needsWaveMatterUniformFallback = (tileUniformPrimaryClass >= surfaceMatterClassCount);
#endif
    if (needsWaveMatterUniformFallback) {
        const uint packedMatterWord = laneValidSurface ? loadDeferredResolvedSurfaceWord(pixelLinearIndex, 6u) : 0u;
        if (tileUniformPrimaryClass >= surfaceMatterClassCount) {
            const uint lanePrimaryClass = min(packedMatterWord & 0x1Fu, surfaceMatterClassCount - 1u);
            tileUniformPrimaryClass =
                resolveUniformMatterClassFromBitMask(WaveActiveBitOr(laneValidSurface ? (1u << lanePrimaryClass) : 0u));
        }
#ifdef DERIVEAN_DEFERRED_TILE_DUAL_MATERIAL
        if (tileUniformSecondaryClass >= surfaceMatterClassCount) {
            const uint laneSecondaryClass = min((packedMatterWord >> 5u) & 0x1Fu, surfaceMatterClassCount - 1u);
            const bool laneHasSecondary = laneValidSurface && (((packedMatterWord >> 10u) & 0x3Fu) >= 3u);
            tileUniformSecondaryClass =
                resolveUniformMatterClassFromBitMask(WaveActiveBitOr(laneHasSecondary ? (1u << laneSecondaryClass) : 0u));
        }
#endif
    }
#endif
    if (!laneValidSurface) {
        discard;
    }
    const uint packedSurfaceNormalWord = loadDeferredResolvedSurfaceWord(pixelLinearIndex, 0u);
#else
    const uint tileUniformPrimaryClass = extractTileUniformPrimaryMatterClass(input.packedTileMetadata);
    const uint tileUniformSecondaryClass = extractTileUniformSecondaryMatterClass(input.packedTileMetadata);
    const bool tileHasCurvature = extractTileHasCurvatureFlag(input.packedTileMetadata);
    const ResolvedSurfaceSample sample =
        hasDepth ? loadDeferredResolvedSurfaceSample(pixelLinearIndex) : (ResolvedSurfaceSample)0;
    const uint channelIdentifier =
        hasDepth ? unpackResolvedSampleChannelIdentifier(sample.word0.w) : visibilityChannelEmptySky;
    const bool laneValidSurface =
        tileAllLanesValid ? pixelInBounds : (hasDepth && channelIdentifier != visibilityChannelEmptySky);
    if (!laneValidSurface) {
        discard;
    }
    const uint packedSurfaceNormalWord = sample.word0.x;
#endif
#else
    if (!WaveActiveAnyTrue(pixelInBounds && depthBits != 0u)) {
        discard;
    }
    if (!pixelInBounds || depthBits == 0u) {
        discard;
    }
    const ResolvedSurfaceSample sample = loadDeferredResolvedSurfaceSample(pixelLinearIndex);
    const uint channelIdentifier = unpackResolvedSampleChannelIdentifier(sample.word0.w);
    if (channelIdentifier == visibilityChannelEmptySky) {
        discard;
    }
    const uint tileUniformPrimaryClass = deferredTileNonUniformMatterClassSentinel;
    const uint tileUniformSecondaryClass = deferredTileNonUniformMatterClassSentinel;
    const bool tileHasCurvature = true;
    const uint packedSurfaceNormalWord = sample.word0.x;
#endif

    const float deviceDepth = asfloat(depthBits);
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        deviceDepth, input.nearAndFarPlanesMeters.x, input.nearAndFarPlanesMeters.y);
    const float3 surfaceOffsetFromEyeMeters = input.eyeRelativeRay * linearViewDepthMeters;
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float3 radialUpUnit = surfacePointMeters / surfaceRadiusMeters;
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    const float3 surfaceNormalUnit = unpackOctahedralNormalSnorm16x2(packedSurfaceNormalWord);
    const float3 materialCoordinatesMeters =
        reconstructChartCoordinatesFromEyeRelative(surfaceOffsetFromEyeMeters, uniforms.eyeMetersAndRadius);
    const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -surfaceOffsetFromEyeMeters / eyeDistanceMeters;
    const float3 anchorPointMeters = surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz;

    const float2 screenTextureCoordinate =
        (float2(pixelCoordinate) + float2(0.5, 0.5)) / float2(max(input.targetDimensions, uint2(1u, 1u)));
    float screenSpaceContactShadow = 1.0;
    float screenSpaceSkyVisibility = 1.0;
    float3 bentAmbientNormalUnit = surfaceNormalUnit;
    if ((uniforms.regionalGeometry.x & 1u) != 0u) {
        const half4 packedContactAndBent = contactShadowBentNormalTexture.SampleLevel(screenTextureCoordinate, 0.0);
        bentAmbientNormalUnit = float3(decodeOctahedralNormalUnorm8x2Half(packedContactAndBent.xy));
        screenSpaceSkyVisibility = float(saturate(packedContactAndBent.z));
        screenSpaceContactShadow = float(saturate(packedContactAndBent.w));
    }
    const bool visibilityBitmaskOcclusionActive = (uniforms.regionalGeometry.x & 2u) != 0u;
    float visibilityBitmaskOcclusion = 1.0;
    float3 visibilityBitmaskMicroBounceRgb = float3(0.0, 0.0, 0.0);
    if (visibilityBitmaskOcclusionActive) {
        const half4 packedBitmaskSample = visibilityBitmaskOcclusionTexture.SampleLevel(screenTextureCoordinate, 0.0);
        visibilityBitmaskMicroBounceRgb = float3(sanitizeHalfRadiance3(packedBitmaskSample.rgb));
        visibilityBitmaskOcclusion = float(saturate(packedBitmaskSample.a));
    }
    const bool radianceCascadesActive = (uniforms.regionalGeometry.x & 4u) != 0u;
    float3 radianceCascadesIndirectRgb = float3(0.0, 0.0, 0.0);
    if (radianceCascadesActive) {
        const half4 packedRadianceCascadeSample =
            radianceCascadesIndirectIrradianceTexture.SampleLevel(screenTextureCoordinate, 0.0);
        radianceCascadesIndirectRgb = float3(sanitizeHalfRadiance3(packedRadianceCascadeSample.rgb));
    }

    const SurfaceSolarEclipseContext solarContext =
        evaluateDeferredSolarDirectionAndVisibility(uniforms, planetCenteredPosition, radialUpUnit);
    const float3 auroraAmbientIrradianceRgb = evaluateDeferredAuroraAmbientIrradiance(bentAmbientNormalUnit);

#ifdef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
    // Specialized low-VGPR daylight terrain path: evaluate lighting first so only compact lighting registers stay live
    // across Sparse Virtual Terrain lookup or streaming PBR + weathering instead of across 18-step horizon + VSM.
    const DeferredSurfaceLightingContext lighting = evaluateDeferredSurfaceLightingContext(
        uniforms, atmosphereLookupUniforms, virtualShadowMapUniforms, solarContext, false, 1.0, 1.0,
        screenSpaceContactShadow, bentAmbientNormalUnit, screenSpaceSkyVisibility, visibilityBitmaskOcclusionActive,
        visibilityBitmaskOcclusion, visibilityBitmaskMicroBounceRgb, radianceCascadesActive,
        radianceCascadesIndirectRgb, auroraAmbientIrradianceRgb, atmosphereDirectTransmittanceTexture,
        virtualShadowPhysicalAtlasTexture, virtualShadowPageTableBuffer, volumetricBeerShadowBuffer,
        visibilityChannelGpuTerrainMeshlet, false, false, false, shadingScreenPositionPixels, anchorPointMeters,
        surfacePointMeters, surfaceOffsetFromEyeMeters,
        surfaceRadiusMeters, planetRadiusMeters, radialUpUnit, surfaceNormalUnit, materialCoordinatesMeters,
        eyeDistanceMeters);
    const ResolvedSurfaceSample sample = loadDeferredResolvedSurfaceSample(pixelLinearIndex);
#ifdef DERIVEAN_DEFERRED_TILE_VIRTUAL_TERRAIN_ONLY
    const float3 reflectedRadiance = evaluateDeferredVirtualTerrainOnlyRadiance(
        sample, materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, viewDirectionUnit, lighting);
#else
#ifdef DERIVEAN_DEFERRED_TILE_FULL_TRIPLANAR
    const bool applyVirtualTerrainInFastTile = true;
#else
    const bool applyVirtualTerrainInFastTile = false;
#endif
    const DeferredTerrainSurfaceState terrainSurfaceState = evaluateDeferredTerrainMatterSurfaceState(
        sample, tileUniformPrimaryClass, tileUniformSecondaryClass, tileHasCurvature, uniforms,
        materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        eyeDistanceMeters, lighting.ambientOcclusion, applyVirtualTerrainInFastTile);
    const float3 reflectedRadiance = evaluateDeferredTerrainRadianceFromSurfaceState(
        terrainSurfaceState, surfaceNormalUnit, viewDirectionUnit, lighting);
#endif
    const half3 surfaceRadianceHalf = composeDeferredFastFroxelAtmosphereHalf(
        reflectedRadiance, float3(0.0, 0.0, 0.0), surfacePointMeters, surfaceOffsetFromEyeMeters, eyeDistanceMeters,
        surfaceRadiusMeters, planetRadiusMeters, radialUpUnit, shadingScreenPositionPixels,
        lighting.atmospherePressureScale);
    DeferredSurfaceShadingOutput output;
#ifndef DERIVEAN_DEFERRED_COARSE_VRS_HALF_RES
    output.depth = deviceDepth;
#endif
    output.color = half4(resolveSurfaceDisplayOutput(
        float3(surfaceRadianceHalf), 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5));
    return output;
#else
#ifdef DERIVEAN_DEFERRED_CLAY_ONLY
    const bool clayGeometryModeEnabled = true;
#else
    const bool clayGeometryModeEnabled = uniforms.regionalGeometry.w != 0u;
#endif
    const bool isThreeDimensionalSurfel = channelIdentifier == visibilityChannelThreeDimensionalSurfel;
    const bool isDynamicVoxel = channelIdentifier == visibilityChannelDynamicSurfaceVoxel;
    const bool isVegetationTuft =
        !clayGeometryModeEnabled && isThreeDimensionalSurfel && (((sample.word0.z >> 24u) & 0xFFu) > 127u);
    const bool sparseSdfBandAActive = (loadDeferredSparseSdfGridFlags() & 1u) != 0u;
    const bool hasPackedConeLighting =
        channelIdentifier == visibilityChannelSparseSignedDistanceField || isThreeDimensionalSurfel;
    const float precomputedConeShadow =
        hasPackedConeLighting ? (1.0 - float((sample.word1.z >> 16u) & 0xFFu) * (1.0 / 255.0)) : 1.0;
    const float precomputedConeOcclusion =
        hasPackedConeLighting ? (1.0 - float((sample.word1.z >> 24u) & 0xFFu) * (1.0 / 255.0)) : 1.0;

    const DeferredSurfaceLightingContext lighting = evaluateDeferredSurfaceLightingContext(
        uniforms, atmosphereLookupUniforms, virtualShadowMapUniforms, solarContext, sparseSdfBandAActive,
        precomputedConeShadow, precomputedConeOcclusion, screenSpaceContactShadow, bentAmbientNormalUnit,
        screenSpaceSkyVisibility, visibilityBitmaskOcclusionActive, visibilityBitmaskOcclusion,
        visibilityBitmaskMicroBounceRgb, radianceCascadesActive, radianceCascadesIndirectRgb,
        auroraAmbientIrradianceRgb, atmosphereDirectTransmittanceTexture, virtualShadowPhysicalAtlasTexture,
        virtualShadowPageTableBuffer, volumetricBeerShadowBuffer, channelIdentifier, isThreeDimensionalSurfel,
        isDynamicVoxel, isVegetationTuft,
        shadingScreenPositionPixels, anchorPointMeters, surfacePointMeters, surfaceOffsetFromEyeMeters,
        surfaceRadiusMeters, planetRadiusMeters, radialUpUnit, surfaceNormalUnit, materialCoordinatesMeters,
        eyeDistanceMeters);

    float3 reflectedRadiance = float3(0.0, 0.0, 0.0);
    float3 directEmissionRadiance = float3(0.0, 0.0, 0.0);
    float resolvedEmissionTemperatureKelvin = 0.0;
    bool useDirectEmissionRadiance = false;
    if (clayGeometryModeEnabled) {
        float bakedOcclusion = 1.0;
        if (!isDynamicVoxel && channelIdentifier != visibilityChannelOpaqueFluid) {
            float3 unusedAlbedoRgb = float3(0.0, 0.0, 0.0);
            unpackGamma2AlbedoAndOcclusionUnorm8x4(sample.word0.y, unusedAlbedoRgb, bakedOcclusion);
        }
        const float combinedIndirectOcclusion =
            saturate(min(saturate(bakedOcclusion), lighting.ambientOcclusion));
        reflectedRadiance = evaluateClayGeometrySolidSurfaceRadiance(
            surfaceNormalUnit, viewDirectionUnit, lighting.diffuseSkyAndBounceIrradiance, lighting.sunDirectionUnit,
            lighting.directSolarIrradianceOverPi, lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPi,
            lighting.flashlightSample, combinedIndirectOcclusion, lighting.screenSpaceMicroBounceIrradiance);
        useDirectEmissionRadiance = true;
    }
#ifndef DERIVEAN_DEFERRED_CLAY_ONLY
    else if (isThreeDimensionalSurfel) {
        reflectedRadiance = evaluateDeferredThreeDimensionalSurfelRadiance(
            sample, surfaceNormalUnit, viewDirectionUnit, lighting.sunDirectionUnit,
            lighting.directSolarIrradianceOverPi, lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPi,
            lighting.diffuseSkyAndBounceIrradiance, lighting.flashlightSample, lighting.ambientOcclusion,
            resolvedEmissionTemperatureKelvin, lighting.screenSpaceMicroBounceIrradiance);
    } else if (isDynamicVoxel) {
        reflectedRadiance = evaluateDeferredDynamicVoxelRadiance(
            sample, surfaceNormalUnit, viewDirectionUnit, lighting.sunDirectionUnit,
            lighting.directSolarIrradianceOverPi, lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPi,
            lighting.lunarIrradianceScale, lighting.diffuseSkyAndBounceIrradiance, lighting.flashlightSample,
            lighting.ambientOcclusion, directEmissionRadiance, lighting.screenSpaceMicroBounceIrradiance);
        useDirectEmissionRadiance = true;
#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    } else if (channelIdentifier == visibilityChannelOpaqueFluid) {
        reflectedRadiance = evaluateDeferredOpaqueFluidRadiance(
            sample, uniforms, materialCoordinatesMeters, surfaceNormalUnit, viewDirectionUnit,
            lighting.sunDirectionUnit, lighting.directSolarIrradianceOverPi, lighting.moonDirectionUnit,
            lighting.directMoonIrradianceOverPi, lighting.diffuseSkyAndBounceIrradiance, lighting.flashlightSample,
            eyeDistanceMeters, lighting.ambientOcclusion, resolvedEmissionTemperatureKelvin,
            lighting.screenSpaceMicroBounceIrradiance);
#endif
    } else {
        const bool isBandBGpuMeshlet = channelIdentifier == visibilityChannelGpuTerrainMeshlet;
        const DeferredTerrainSurfaceState terrainSurfaceState = evaluateDeferredTerrainMatterSurfaceState(
            sample, tileUniformPrimaryClass, tileUniformSecondaryClass, tileHasCurvature, uniforms,
            materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit,
            eyeDistanceMeters, lighting.ambientOcclusion, isBandBGpuMeshlet);
        resolvedEmissionTemperatureKelvin = terrainSurfaceState.surfaceTemperatureKelvin;
        reflectedRadiance = evaluateDeferredTerrainRadianceFromSurfaceState(
            terrainSurfaceState, surfaceNormalUnit, viewDirectionUnit, lighting);
    }
#endif

    DeferredSurfaceShadingOutput output;
#ifndef DERIVEAN_DEFERRED_COARSE_VRS_HALF_RES
    output.depth = deviceDepth;
#endif
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    const float3 emissionRadiance = useDirectEmissionRadiance
        ? directEmissionRadiance
        : resolveSurfaceEmissionRadiance(resolvedEmissionTemperatureKelvin, uniforms.ambientMoltenSkinParameters);
    const half3 surfaceRadianceHalf = composeDeferredFastFroxelAtmosphereHalf(
        reflectedRadiance, emissionRadiance, surfacePointMeters, surfaceOffsetFromEyeMeters, eyeDistanceMeters,
        surfaceRadiusMeters, planetRadiusMeters, radialUpUnit, shadingScreenPositionPixels,
        lighting.atmospherePressureScale);
    output.color = half4(resolveSurfaceDisplayOutput(
        float3(surfaceRadianceHalf), 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5));
    return output;
#else
    const float3 valleyTerrainBounceRadiance =
        loadVolumetricBeerShadowTerrainBounceRadiance(volumetricBeerShadowBuffer);
    if (useDirectEmissionRadiance) {
        const float3 resolvedRadiance = applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
            volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
            aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, reflectedRadiance + directEmissionRadiance,
            surfacePointMeters, surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
            uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
            uniforms.localMoonDirectionAndIrradianceScale.xyz, uniforms.localMoonDirectionAndIrradianceScale.w,
            planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, lighting.atmospherePressureScale,
            uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
            uniforms.regionalGeometry.y != 0u, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy,
            uniforms.cascadeAnchorSurfacePointAndReserved.w, uniforms.surfaceWeatheringAndValleyHazeParameters,
            uniforms.flashlightConeAndReferenceDistance.w, valleyTerrainBounceRadiance,
            (uniforms.regionalGeometry.x & 16u) != 0u, uniforms.solarIrradianceAndLightingOptions.y);
        output.color = half4(
            resolveSurfaceDisplayOutput(resolvedRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5));
        return output;
    }
    output.color = half4(finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        resolvedEmissionTemperatureKelvin, surfacePointMeters, surfaceOffsetFromEyeMeters, input.clipPosition.xy,
        planetRadiusMeters, lighting.atmospherePressureScale, valleyTerrainBounceRadiance));
    return output;
#endif
#endif
}
