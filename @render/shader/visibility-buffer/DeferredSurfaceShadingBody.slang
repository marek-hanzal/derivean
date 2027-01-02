// Cohesive Fullscreen Deferred Surface Shading Body (288 lines; shared across Clay, FastFroxel, and FullAnalytical
// PSOs to keep lighting, exposure, and aerial perspective bit-consistent across visibility channels).
// Evaluates Sparse Virtual Terrain Texturing (1 fetch/atlas on cache hit) with seamless analytic PBR fallback,
// Virtual Shadow Maps + clipmap/SDF/contact shadows, Visibility Bitmask AO & 1-bounce micro-bounce, bent-normal sky
// ambient, clipmap bounce, and froxel aerial
// perspective EXACTLY ONCE per visible opaque pixel and exports reversed-Z depth.
#pragma once

#include "contact-shadows/ContactShadowsCommon.slang"
#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"
#include "sparse-sdf/SparseSdfSharedTypes.slang"
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"
#ifdef DERIVEAN_DEFERRED_CLAY_ONLY
#include "planet-surface/SurfaceDielectricShading.slang"
#else
#include "visibility-buffer/DeferredSurfaceChannelShading.slang"
#endif
#include "visibility-buffer/DeferredSurfaceLightingSetup.slang"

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
[[vk::binding(15, 2)]] Texture3D<uint> sparseSdfIndirectionClipmap : register(t15, space2);

#ifndef DERIVEAN_DEFERRED_CLAY_ONLY
#define DERIVEAN_DEFERRED_VIRTUAL_TERRAIN_TEXTURING 1
#include "visibility-buffer/DeferredTerrainMatterShading.slang"
#endif

struct DeferredFullscreenFragmentInput {
    float4 clipPosition : SV_Position;
    float3 eyeRelativeRay : TEXCOORD0;
    nointerpolation float2 nearAndFarPlanesMeters : TEXCOORD1;
    nointerpolation uint2 targetDimensions : TEXCOORD2;
};

struct DeferredSurfaceShadingOutput {
    half4 color : SV_Target;
    float depth : SV_Depth;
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

uint loadDeferredSparseSdfGridFlags() {
#ifdef DERIVEAN_DXIL
    // Byte offset of SparseSdfGridUniforms.clipmapDimensionsAndCounts.w = 6*16 + 9*16 + 12 = 252.
    return sparseSdfGridStateBuffer.Load(252u);
#else
    return sparseSdfGridStateBuffer[0u].clipmapDimensionsAndCounts.w;
#endif
}

[shader("fragment")]
DeferredSurfaceShadingOutput fragmentMain(DeferredFullscreenFragmentInput input) {
    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    if (pixelCoordinate.x >= input.targetDimensions.x || pixelCoordinate.y >= input.targetDimensions.y) {
        discard;
    }
    const uint pixelLinearIndex = pixelCoordinate.y * input.targetDimensions.x + pixelCoordinate.x;
    const uint depthBits = loadDeferredVisibilityDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        discard;
    }
    const ResolvedSurfaceSample sample = loadDeferredResolvedSurfaceSample(pixelLinearIndex);
    const uint channelIdentifier = unpackResolvedSampleChannelIdentifier(sample.word0.w);
    if (channelIdentifier == visibilityChannelEmptySky) {
        discard;
    }

    const float deviceDepth = asfloat(depthBits);
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        deviceDepth, input.nearAndFarPlanesMeters.x, input.nearAndFarPlanesMeters.y);
    const float3 surfaceOffsetFromEyeMeters = input.eyeRelativeRay * linearViewDepthMeters;
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float3 radialUpUnit = surfacePointMeters / surfaceRadiusMeters;
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    const float3 surfaceNormalUnit = unpackOctahedralNormalSnorm16x2(sample.word0.x);
    const float3 materialCoordinatesMeters =
        reconstructChartCoordinatesFromEyeRelative(surfaceOffsetFromEyeMeters, uniforms.eyeMetersAndRadius);
    const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -surfaceOffsetFromEyeMeters / eyeDistanceMeters;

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
    const DeferredSurfaceLightingContext lighting = evaluateDeferredSurfaceLightingContext(
        uniforms, atmosphereLookupUniforms, virtualShadowMapUniforms, sparseSdfBandAActive, precomputedConeShadow,
        precomputedConeOcclusion, screenSpaceContactShadow, bentAmbientNormalUnit, screenSpaceSkyVisibility,
        visibilityBitmaskOcclusionActive, visibilityBitmaskOcclusion, visibilityBitmaskMicroBounceRgb,
        atmosphereDirectTransmittanceTexture, virtualShadowPhysicalAtlasTexture, virtualShadowPageTableBuffer,
        channelIdentifier, isThreeDimensionalSurfel, isDynamicVoxel, isVegetationTuft, input.clipPosition.xy,
        anchorPointMeters, surfacePointMeters, surfaceOffsetFromEyeMeters, surfaceRadiusMeters, planetRadiusMeters,
        radialUpUnit, planetCenteredPosition, surfaceNormalUnit, materialCoordinatesMeters, eyeDistanceMeters);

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
        reflectedRadiance = evaluateDeferredTerrainMatterRadiance(
            sample, uniforms, materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, viewDirectionUnit,
            lighting.sunDirectionUnit, lighting.directSolarIrradianceOverPi, lighting.moonDirectionUnit,
            lighting.directMoonIrradianceOverPi, lighting.diffuseSkyAndBounceIrradiance, lighting.flashlightSample,
            eyeDistanceMeters, lighting.ambientOcclusion, isBandBGpuMeshlet, resolvedEmissionTemperatureKelvin,
            lighting.screenSpaceMicroBounceIrradiance);
    }
#endif

    DeferredSurfaceShadingOutput output;
    output.depth = deviceDepth;
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    const float3 emissionRadiance = useDirectEmissionRadiance
        ? directEmissionRadiance
        : resolveSurfaceEmissionRadiance(resolvedEmissionTemperatureKelvin, uniforms.ambientMoltenSkinParameters);
    half3 surfaceRadianceHalf = min(
        clampLinearRadianceToSafeHalf3(reflectedRadiance) + clampLinearRadianceToSafeHalf3(emissionRadiance),
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    if (lighting.atmospherePressureScale > 0.0 && eyeDistanceMeters > 1.0e-3) {
        float3 airTransmittance = float3(1.0, 1.0, 1.0);
        float3 airInscatter = float3(0.0, 0.0, 0.0);
        sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
            aerialPerspectiveInscatterTexture, aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms,
            input.clipPosition.xy, eyeDistanceMeters, airTransmittance, airInscatter);
        composeLocalValleyHeightHaze(
            surfacePointMeters, surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
            uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x, planetRadiusMeters,
            lighting.atmospherePressureScale, uniforms.atmosphericOptics, uniforms.surfaceWeatheringAndValleyHazeParameters,
            airTransmittance, airInscatter, eyeDistanceMeters, surfaceRadiusMeters, radialUpUnit,
            uniforms.flashlightConeAndReferenceDistance.w, atmosphereLookupUniforms.normalizedAfterglowAndReserved.w);
        const half3 airTransmittanceHalf = half3(saturate(airTransmittance));
        const half3 airInscatterHalf = clampLinearRadianceToSafeHalf3(airInscatter);
        surfaceRadianceHalf = min(
            surfaceRadianceHalf * airTransmittanceHalf + airInscatterHalf,
            half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                  half(maximumSafeHalfFloatRadiance)));
    }
    output.color = half4(resolveSurfaceDisplayOutput(
        float3(surfaceRadianceHalf), 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5));
    return output;
#else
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
            uniforms.flashlightConeAndReferenceDistance.w);
        output.color = half4(
            resolveSurfaceDisplayOutput(resolvedRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5));
        return output;
    }
    output.color = half4(finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        resolvedEmissionTemperatureKelvin, surfacePointMeters, surfaceOffsetFromEyeMeters, input.clipPosition.xy,
        planetRadiusMeters, lighting.atmospherePressureScale));
    return output;
#endif
}
