// Pass 1 of Frostbite / Wronski Exponential-Depth 3D Froxel Volumetric Fog (160x90x64, RGBA16F):
// Evaluates continuous atmospheric medium + full directional/indirect/local lighting at one STBN-jittered sample per
// froxel, then blends with world-space unjittered temporal reprojection (stationary alpha = 0.08, velocity- and
// flash-adaptive) into the current per-froxel scattering-and-extinction 3D volume.
// References: Wronski (SIGGRAPH 2014); Hillaire (SIGGRAPH 2015, Frostbite); Wolfe et al. (EGSR 2022) (docs/credits.md).
#include "volumetric-fog/VolumetricFogLighting.slang"

#ifdef DERIVEAN_DXIL
Sampler3D<half4> previousFroxelVolumeTexture : register(t0, space0) : register(s0, space0);
Sampler3D spatiotemporalBlueNoiseTexture : register(t1, space0) : register(s1, space0);
Sampler3D<half4> volumetricCloudShapeTexture : register(t2, space0) : register(s2, space0);
Sampler3D<half4> volumetricCloudDetailTexture : register(t3, space0) : register(s3, space0);
Sampler3D sparseSdfBrickAtlasTexture : register(t4, space0) : register(s4, space0);
Sampler2D virtualShadowPhysicalAtlasTexture : register(t5, space0) : register(s5, space0);
Sampler2DArray surfaceLightingClipmapHeightTexture : register(t6, space0) : register(s6, space0);
Sampler2DArray surfaceLightingClipmapIndirectTexture : register(t7, space0) : register(s7, space0);
Sampler2D<half4> atmosphereDirectTransmittanceTexture : register(t8, space0) : register(s8, space0);
Sampler2D<half4> radianceCascadesIndirectTexture : register(t9, space0) : register(s9, space0);
Sampler2D hierarchicalDepthPyramidTexture : register(t10, space0) : register(s10, space0);
Texture3D<uint> sparseSdfIndirectionClipmapTexture : register(t11, space0);
ColumnContextClipmapBuffer columnContextClipmap : register(t12, space0);
ByteAddressBuffer sparseSdfGridStateBuffer : register(t13, space0);
VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer : register(t14, space0);
AuroraAmbientIrradianceReadBuffer auroraAmbientIrradianceBuffer : register(t15, space0);
VolumetricFogLocalLightReadBuffer volumetricFogLocalLightsBuffer : register(t16, space0);
VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer : register(t17, space0);
WTexture3D<float4> currentFroxelScatteringAndExtinctionTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowMapUniforms : register(b2, space2);
ConstantBuffer<VolumetricFogInjectUniforms> injectUniforms : register(b3, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowMapUniforms;
[[vk::binding(3, 2)]] ConstantBuffer<VolumetricFogInjectUniforms> injectUniforms;
[[vk::binding(12, 0)]] ColumnContextClipmapBuffer columnContextClipmap;
[[vk::binding(13, 0)]] StructuredBuffer<SparseSdfGridUniforms> sparseSdfGridStateBuffer;
[[vk::binding(14, 0)]] VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer;
[[vk::binding(15, 0)]] AuroraAmbientIrradianceReadBuffer auroraAmbientIrradianceBuffer;
[[vk::binding(16, 0)]] VolumetricFogLocalLightReadBuffer volumetricFogLocalLightsBuffer;
[[vk::binding(17, 0)]] VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer;
[[vk::binding(0, 0)]] Sampler3D<half4> previousFroxelVolumeTexture;
[[vk::binding(1, 0)]] Sampler3D spatiotemporalBlueNoiseTexture;
[[vk::binding(2, 0)]] Sampler3D<half4> volumetricCloudShapeTexture;
[[vk::binding(3, 0)]] Sampler3D<half4> volumetricCloudDetailTexture;
[[vk::binding(4, 0)]] Sampler3D sparseSdfBrickAtlasTexture;
[[vk::binding(5, 0)]] Sampler2D virtualShadowPhysicalAtlasTexture;
[[vk::binding(6, 0)]] Sampler2DArray surfaceLightingClipmapHeightTexture;
[[vk::binding(7, 0)]] Sampler2DArray surfaceLightingClipmapIndirectTexture;
[[vk::binding(8, 0)]] Sampler2D<half4> atmosphereDirectTransmittanceTexture;
[[vk::binding(9, 0)]] Sampler2D<half4> radianceCascadesIndirectTexture;
[[vk::binding(10, 0)]] Sampler2D hierarchicalDepthPyramidTexture;
[[vk::binding(11, 0)]] Texture3D<uint> sparseSdfIndirectionClipmapTexture;
[[vk::binding(0, 1)]] WTexture3D<float4> currentFroxelScatteringAndExtinctionTexture;
#endif

SparseSdfGridUniforms loadVolumetricFogSparseSdfGridUniforms() {
#ifdef DERIVEAN_DXIL
    return sparseSdfGridStateBuffer.Load<SparseSdfGridUniforms>(0u);
#else
    return sparseSdfGridStateBuffer[0u];
#endif
}

float4 sanitizeFroxelScatteringAndExtinction(float4 rawValue) {
    const float3 finiteScatter = float3(
        (isnan(rawValue.x) || isinf(rawValue.x)) ? 0.0 : clamp(rawValue.x, 0.0, volumetricFogSafeMaximumHalfRadiance),
        (isnan(rawValue.y) || isinf(rawValue.y)) ? 0.0 : clamp(rawValue.y, 0.0, volumetricFogSafeMaximumHalfRadiance),
        (isnan(rawValue.z) || isinf(rawValue.z)) ? 0.0 : clamp(rawValue.z, 0.0, volumetricFogSafeMaximumHalfRadiance));
    const float finiteExtinction =
        (isnan(rawValue.w) || isinf(rawValue.w)) ? 0.0 : clamp(rawValue.w, 0.0, 2.0);
    return float4(finiteScatter, finiteExtinction);
}

[numthreads(8, 6, 4)]
[shader("compute")]
void computeMain(uint3 froxelCoordinate : SV_DispatchThreadID) {
    const uint3 gridDimensions = injectUniforms.gridDimensionsAndFrameIndex.xyz;
    if (froxelCoordinate.x >= gridDimensions.x || froxelCoordinate.y >= gridDimensions.y ||
        froxelCoordinate.z >= gridDimensions.z) {
        return;
    }

    const float2 viewportNormalizedCoordinate =
        (float2(froxelCoordinate.xy) + float2(0.5, 0.5)) / float2(gridDimensions.xy);
    const float3 eyeRelativeRay = reconstructVolumetricFogEyeRelativeRay(cameraFrame, viewportNormalizedCoordinate);
    const float rayLengthOverViewZ = max(length(eyeRelativeRay), 1.0e-5);
    const float3 viewDirectionUnit = eyeRelativeRay / rayLengthOverViewZ;

    const uint featureFlags = injectUniforms.featureFlagsAndLightCount.x;
    const bool columnContextActive = (featureFlags & volumetricFogFeatureFlagColumnContextClipmapActive) != 0u;
    const bool sparseSignedDistanceActive = (featureFlags & volumetricFogFeatureFlagSparseSignedDistanceActive) != 0u;
    const bool surfaceClipmapActive = (featureFlags & volumetricFogFeatureFlagSurfaceClipmapActive) != 0u;
    const bool temporalHistoryValid = (featureFlags & volumetricFogFeatureFlagTemporalHistoryValid) != 0u;
    const bool hierarchicalDepthActive = (featureFlags & volumetricFogFeatureFlagHierarchicalDepthActive) != 0u;
    const bool spatiotemporalJitterEnabled =
        (featureFlags & volumetricFogFeatureFlagSpatiotemporalJitterEnabled) != 0u;

    const float2 backingTargetSize = max(float2(cameraFrame.targetAndViewportDimensions.xy), float2(1.0, 1.0));
    const float2 backingViewportOrigin = float2(cameraFrame.targetAndViewportDimensions.zw);
    const float2 backingViewportExtent = max(float2(cameraFrame.viewportExtentAndReserved.xy), float2(1.0, 1.0));
    const float2 backingTextureCoordinate =
        saturate((backingViewportOrigin + viewportNormalizedCoordinate * backingViewportExtent) / backingTargetSize);

    // 4-tap conservative Reversed-Z min-depth Hi-Z early-out covering [froxelCenter - 1.5*footprint, +1.5*footprint]
    // (full +/-1 froxel Pass 3 trilinear neighborhood across arbitrary NPOT resolutions such as 1920x1080): only culls
    // deep behind-cliff froxels when all 4 corners are opaque (> 1e-6) and strictly closer than slice front depth.
    if (hierarchicalDepthActive && froxelCoordinate.z > 0u) {
        const float2 froxelFootprintPixels = backingViewportExtent / max(float2(gridDimensions.xy), float2(1.0, 1.0));
        const float maximumFootprintAxis = max(froxelFootprintPixels.x, froxelFootprintPixels.y);
        const float maximumMipLevel = float(max(injectUniforms.featureFlagsAndLightCount.z, 1u) - 1u);
        const float conservativeTileMip =
            clamp(ceil(log2(max(maximumFootprintAxis * 3.0, 1.0))), 0.0, maximumMipLevel);
        const float2 halfFootprintCoordinate = (froxelFootprintPixels * 1.5) / backingTargetSize;
        const float2 minimumViewportCoordinate = backingViewportOrigin / backingTargetSize;
        const float2 maximumViewportCoordinate =
            max(backingViewportOrigin + backingViewportExtent - float2(0.5, 0.5), backingViewportOrigin) /
            backingTargetSize;
        const float2 minimumCornerCoordinate =
            clamp(backingTextureCoordinate - halfFootprintCoordinate, minimumViewportCoordinate, maximumViewportCoordinate);
        const float2 maximumCornerCoordinate =
            clamp(backingTextureCoordinate + halfFootprintCoordinate, minimumViewportCoordinate, maximumViewportCoordinate);
        const float depthTopLeft =
            hierarchicalDepthPyramidTexture.SampleLevel(minimumCornerCoordinate, conservativeTileMip).r;
        const float depthTopRight = hierarchicalDepthPyramidTexture.SampleLevel(
            float2(maximumCornerCoordinate.x, minimumCornerCoordinate.y), conservativeTileMip).r;
        const float depthBottomLeft = hierarchicalDepthPyramidTexture.SampleLevel(
            float2(minimumCornerCoordinate.x, maximumCornerCoordinate.y), conservativeTileMip).r;
        const float depthBottomRight =
            hierarchicalDepthPyramidTexture.SampleLevel(maximumCornerCoordinate, conservativeTileMip).r;
        const float minimumNeighborhoodDeviceDepth =
            min(min(depthTopLeft, depthTopRight), min(depthBottomLeft, depthBottomRight));
        if (minimumNeighborhoodDeviceDepth > 1.0e-6) {
            const float farthestSurfaceLinearDepthMeters = convertVisibilityDepthToLinearMeters(
                minimumNeighborhoodDeviceDepth, cameraFrame.viewLookAndNearPlaneMeters.w,
                cameraFrame.viewRightScaledAndFarPlaneMeters.w);
            const float sliceFrontViewDepthMeters = volumetricFogSliceIndexToViewDepthMeters(
                injectUniforms.depthDistributionParameters, froxelCoordinate.z, gridDimensions.z, 0.0);
            if (sliceFrontViewDepthMeters > farthestSurfaceLinearDepthMeters * 1.15 + 12.0) {
                currentFroxelScatteringAndExtinctionTexture.Store(froxelCoordinate, float4(0.0, 0.0, 0.0, 0.0));
                return;
            }
        }
    }

    // 1-sample Spatiotemporal Blue Noise (STBN) sub-slice depth jitter in [0.05, 0.95] when temporally reprojected,
    // collapsing cleanly to the exact noise-free slice midpoint 0.5 on cold frame 0 / post-cut / deterministic-repeat.
    const float blueNoiseJitter =
        sampleSpatiotemporalBlueNoise(spatiotemporalBlueNoiseTexture, froxelCoordinate,
                                      injectUniforms.gridDimensionsAndFrameIndex.w);
    const float jitteredSubFraction =
        (temporalHistoryValid && spatiotemporalJitterEnabled) ? lerp(0.05, 0.95, blueNoiseJitter) : 0.5;
    const float jitteredViewDepthMeters = volumetricFogSliceIndexToViewDepthMeters(
        injectUniforms.depthDistributionParameters, froxelCoordinate.z, gridDimensions.z, jitteredSubFraction);
    const float3 jitteredEyeRelativePoint = eyeRelativeRay * jitteredViewDepthMeters;
    const float jitteredEyeDistanceMeters = jitteredViewDepthMeters * rayLengthOverViewZ;

    SparseSdfGridUniforms gridUniforms = (SparseSdfGridUniforms)0;
    if (columnContextActive || sparseSignedDistanceActive) {
        gridUniforms = loadVolumetricFogSparseSdfGridUniforms();
    }

    const VolumetricFogMediumSample medium = evaluateVolumetricFogMedium(
        surfaceUniforms, injectUniforms, gridUniforms, columnContextActive, sparseSignedDistanceActive,
        surfaceClipmapActive, volumetricCloudShapeTexture, volumetricCloudDetailTexture, sparseSdfBrickAtlasTexture,
        sparseSdfIndirectionClipmapTexture, columnContextClipmap, surfaceLightingClipmapHeightTexture,
        jitteredEyeRelativePoint, jitteredEyeDistanceMeters);

    const float3 currentInScatterRgb = evaluateVolumetricFogInScattering(
        cameraFrame, surfaceUniforms, virtualShadowMapUniforms, injectUniforms, gridUniforms, medium,
        jitteredEyeRelativePoint, viewDirectionUnit, backingTextureCoordinate, jitteredViewDepthMeters,
        jitteredEyeDistanceMeters, sparseSdfBrickAtlasTexture, sparseSdfIndirectionClipmapTexture,
        virtualShadowPhysicalAtlasTexture, virtualShadowPageTableBuffer, surfaceLightingClipmapHeightTexture,
        surfaceLightingClipmapIndirectTexture, atmosphereDirectTransmittanceTexture, radianceCascadesIndirectTexture,
        hierarchicalDepthPyramidTexture, auroraAmbientIrradianceBuffer, volumetricFogLocalLightsBuffer,
        volumetricBeerShadowBuffer);

    float4 resolvedScatteringAndExtinction =
        sanitizeFroxelScatteringAndExtinction(float4(currentInScatterRgb, medium.extinctionPerMeter));

    // World-space unjittered temporal reprojection (Hillaire SIGGRAPH 2015) with velocity- & flash-adaptive EMA blend.
    if (temporalHistoryValid) {
        const float unjitteredViewDepthMeters = volumetricFogSliceIndexToViewDepthMeters(
            injectUniforms.depthDistributionParameters, froxelCoordinate.z, gridDimensions.z, 0.5);
        const float3 unjitteredEyeRelativePoint = eyeRelativeRay * unjitteredViewDepthMeters;
        const float3 previousEyeRelativePoint =
            unjitteredEyeRelativePoint + injectUniforms.cameraDisplacementAndTemporalAlpha.xyz;
        const float4 previousClipPosition =
            mul(injectUniforms.previousUnjitteredViewProjection, float4(previousEyeRelativePoint, 1.0));
        const float fogNearPlaneMeters = injectUniforms.depthDistributionParameters.x;
        const float fogFarPlaneMeters = injectUniforms.depthDistributionParameters.y;
        if (previousClipPosition.w > fogNearPlaneMeters && previousClipPosition.w < fogFarPlaneMeters) {
            const float2 previousNormalizedDevice = previousClipPosition.xy * rcp(previousClipPosition.w);
            const float2 previousViewportCoordinate =
                float2(previousNormalizedDevice.x * 0.5 + 0.5, 0.5 - previousNormalizedDevice.y * 0.5);
            if (previousViewportCoordinate.x > 0.002 && previousViewportCoordinate.x < 0.998 &&
                previousViewportCoordinate.y > 0.002 && previousViewportCoordinate.y < 0.998) {
                const float previousSliceNormalized = volumetricFogViewDepthMetersToSliceNormalized(
                    injectUniforms.depthDistributionParameters, previousClipPosition.w);
                const float4 previousScatteringAndExtinction = sanitizeFroxelScatteringAndExtinction(
                    float4(previousFroxelVolumeTexture.SampleLevel(
                        float3(previousViewportCoordinate, previousSliceNormalized), 0.0)));
                const float screenVelocity = length(previousViewportCoordinate - viewportNormalizedCoordinate);
                const float currentLuminance =
                    dot(resolvedScatteringAndExtinction.rgb, float3(0.2126, 0.7152, 0.0722));
                const float previousLuminance =
                    dot(previousScatteringAndExtinction.rgb, float3(0.2126, 0.7152, 0.0722));
                const float flashContrast =
                    (injectUniforms.featureFlagsAndLightCount.y > 0u)
                        ? (abs(currentLuminance - previousLuminance) / max(currentLuminance + previousLuminance, 0.05))
                        : 0.0;
                const float baseAlpha = clamp(injectUniforms.cameraDisplacementAndTemporalAlpha.w, 0.04, 0.50);
                // Reject previously Hi-Z-culled empty history on silhouette disocclusion so panning behind cliffs
                // never blends zeroed void into newly revealed fog.
                const bool disoccludedFromCulledHistory =
                    previousScatteringAndExtinction.a <= 1.0e-6 && resolvedScatteringAndExtinction.a > 1.0e-5;
                const float adaptiveAlpha = disoccludedFromCulledHistory
                                                ? 1.0
                                                : clamp(baseAlpha + screenVelocity * 4.5 + flashContrast * 0.28,
                                                        baseAlpha, 0.65);
                resolvedScatteringAndExtinction =
                    lerp(previousScatteringAndExtinction, resolvedScatteringAndExtinction, adaptiveAlpha);
            }
        }
    }

    currentFroxelScatteringAndExtinctionTexture.Store(froxelCoordinate, resolvedScatteringAndExtinction);
}
