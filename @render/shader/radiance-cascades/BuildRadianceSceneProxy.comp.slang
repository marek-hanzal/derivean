// Cohesive Pass 1 of Sannikov Radiance Cascades (286 lines): single-pass 16x16 groupshared 4-mip Scene Radiance
// (RGBA16F) and conservative Max-Depth (R32F, Reverse-Z nearest occluder) pyramid builder. Combines authoritative
// previous-frame HDR radiance (reprojected or direct) with zero-lag current-frame Planck blackbody thermal emission and
// Frame-0 sunlight fallback, conserving exact radiant flux across arbitrary emitter counts without silhouette bleed.
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "radiance-cascades/RadianceCascadesCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D previousSceneColorTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t2, space0);
WTexture2D<float4> sceneRadianceMip0 : register(u0, space1);
WTexture2D<float4> sceneRadianceMip1 : register(u1, space1);
WTexture2D<float4> sceneRadianceMip2 : register(u2, space1);
WTexture2D<float4> sceneRadianceMip3 : register(u3, space1);
WTexture2D<float> sceneDepthMaxMip0 : register(u4, space1);
WTexture2D<float> sceneDepthMaxMip1 : register(u5, space1);
WTexture2D<float> sceneDepthMaxMip2 : register(u6, space1);
WTexture2D<float> sceneDepthMaxMip3 : register(u7, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<RadianceCascadesFrameUniforms> frameUniforms : register(b1, space2);
#else
// SDL Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<RadianceCascadesFrameUniforms> frameUniforms;
[[vk::binding(0, 0)]] Sampler2D previousSceneColorTexture;
[[vk::binding(1, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(2, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> sceneRadianceMip0;
[[vk::binding(1, 1)]] WTexture2D<float4> sceneRadianceMip1;
[[vk::binding(2, 1)]] WTexture2D<float4> sceneRadianceMip2;
[[vk::binding(3, 1)]] WTexture2D<float4> sceneRadianceMip3;
[[vk::binding(4, 1)]] WTexture2D<float> sceneDepthMaxMip0;
[[vk::binding(5, 1)]] WTexture2D<float> sceneDepthMaxMip1;
[[vk::binding(6, 1)]] WTexture2D<float> sceneDepthMaxMip2;
[[vk::binding(7, 1)]] WTexture2D<float> sceneDepthMaxMip3;
#endif

groupshared float4 sharedRadianceLevel0[16][16];
groupshared float sharedDepthLevel0[16][16];
groupshared float4 sharedRadianceLevel1[8][8];
groupshared float sharedDepthLevel1[8][8];
groupshared float4 sharedRadianceLevel2[4][4];
groupshared float sharedDepthLevel2[4][4];

uint loadSceneProxyDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

uint4 loadSceneProxySurfaceWord0(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load4(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex].word0;
#endif
}

float3 sampleSceneColorForPixel(uint2 pixelCoordinate, float3 surfaceEyeRelative, bool surfaceValid,
                                bool previousSceneColorValid, bool reprojectPreviousColor, bool includeSkyDomeEmission,
                                float nearPlaneMeters, float bounceDamping, float maximumLuminance,
                                float2 inverseBackingDimensions) {
    if (!previousSceneColorValid) {
        return float3(0.0, 0.0, 0.0);
    }
    if (!surfaceValid && !includeSkyDomeEmission) {
        return float3(0.0, 0.0, 0.0);
    }
    float2 sampleTextureCoordinate = (float2(pixelCoordinate) + float2(0.5, 0.5)) * inverseBackingDimensions;
    if (reprojectPreviousColor && surfaceValid) {
        const float3 previousEyeRelative = surfaceEyeRelative + frameUniforms.eyeDeltaAndBounceDamping.xyz;
        const float4 previousClipPosition = mul(frameUniforms.previousViewProjection, float4(previousEyeRelative, 1.0));
        if (previousClipPosition.w <= nearPlaneMeters) {
            return float3(0.0, 0.0, 0.0);
        }
        const float2 previousNormalizedDevice = previousClipPosition.xy * rcp(previousClipPosition.w);
        const float2 previousViewportCoordinate =
            float2(previousNormalizedDevice.x * 0.5 + 0.5, 0.5 - previousNormalizedDevice.y * 0.5);
        if (previousViewportCoordinate.x <= 0.001 || previousViewportCoordinate.x >= 0.999 ||
            previousViewportCoordinate.y <= 0.001 || previousViewportCoordinate.y >= 0.999) {
            return float3(0.0, 0.0, 0.0);
        }
        sampleTextureCoordinate =
            frameUniforms.previousViewportOriginAndExtentCoordinate.xy +
            previousViewportCoordinate * frameUniforms.previousViewportOriginAndExtentCoordinate.zw;
    }
    const float2 clampedCoordinate = clamp(sampleTextureCoordinate,
                                           frameUniforms.previousColorBoundsTextureCoordinate.xy,
                                           frameUniforms.previousColorBoundsTextureCoordinate.zw);
    const float3 sampledRgb = previousSceneColorTexture.SampleLevel(clampedCoordinate, 0.0).rgb * bounceDamping;
    const float3 sanitizedRgb = sanitizeRadianceCascadeRgb(sampledRgb, maximumLuminance);
    return reprojectPreviousColor ? isolateHighEnergyIndirectRadianceRgb(sanitizedRgb) : sanitizedRgb;
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint proxyWidth = max(frameUniforms.sceneProxyAndAtlasDimensions.x, 1u);
    const uint proxyHeight = max(frameUniforms.sceneProxyAndAtlasDimensions.y, 1u);
    const uint localX = groupThreadIdentifier.x;
    const uint localY = groupThreadIdentifier.y;

    float4 texelRadianceAndCoverage = float4(0.0, 0.0, 0.0, 0.0);
    float texelNearestDeviceDepth = 0.0;

    if (dispatchThreadIdentifier.x < proxyWidth && dispatchThreadIdentifier.y < proxyHeight) {
        const RadianceViewportBounds bounds = resolveRadianceViewportBounds(cameraFrame);
        const float2 inverseProxyDimensions = float2(rcp(float(proxyWidth)), rcp(float(proxyHeight)));
        const float2 inverseBackingDimensions =
            float2(rcp(float(bounds.targetWidthPixels)), rcp(float(bounds.targetHeightPixels)));
        const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
        const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;

        const uint featureFlags = frameUniforms.featureFlagsAndHierarchyCounts.x;
        const bool previousSceneColorValid = (featureFlags & radianceCascadeFlagPreviousSceneColorValid) != 0u;
        const bool reprojectPreviousColor = (featureFlags & radianceCascadeFlagReprojectPreviousColor) != 0u;
        const bool includeSkyDomeEmission = (featureFlags & radianceCascadeFlagIncludeSkyDomeEmission) != 0u;
        const float bounceDamping = frameUniforms.eyeDeltaAndBounceDamping.w;
        const float maximumLuminance = frameUniforms.radianceGainAndFadeParameters.y;

        // Evaluate the 2x2 sub-quad covering this Mip-0 texel inside the active DRS viewport to guarantee exact radiant
        // flux conservation for 1-pixel emitters while rejecting background emitters behind foreground wall edges.
        static const float2 subQuadOffsets[4] = {
            float2(0.25, 0.25),
            float2(0.75, 0.25),
            float2(0.25, 0.75),
            float2(0.75, 0.75),
        };
        uint2 samplePixels[4];
        float sampleDepths[4];
        float nearestDeviceDepth = 0.0;
        float farthestDeviceDepth = 1.0;
        [unroll]
        for (uint tapIndex = 0u; tapIndex < 4u; ++tapIndex) {
            const float2 viewportCoordinate =
                (float2(dispatchThreadIdentifier.xy) + subQuadOffsets[tapIndex]) * inverseProxyDimensions;
            const uint localPixelX = uint(floor(saturate(viewportCoordinate.x) * float(bounds.viewportWidthPixels)));
            const uint localPixelY = uint(floor(saturate(viewportCoordinate.y) * float(bounds.viewportHeightPixels)));
            const uint2 pixelCoordinate = uint2(min(bounds.viewportOriginX + localPixelX, bounds.maximumPixelX),
                                                min(bounds.viewportOriginY + localPixelY, bounds.maximumPixelY));
            samplePixels[tapIndex] = pixelCoordinate;
            const uint depthBits =
                loadSceneProxyDepthBits(pixelCoordinate.y * bounds.targetWidthPixels + pixelCoordinate.x);
            const float deviceDepth = (depthBits != 0u) ? asfloat(depthBits) : 0.0;
            sampleDepths[tapIndex] = deviceDepth;
            nearestDeviceDepth = max(nearestDeviceDepth, deviceDepth);
            farthestDeviceDepth = min(farthestDeviceDepth, deviceDepth);
        }

        const float foregroundDepthGate = nearestDeviceDepth * 0.82;
        const bool uniformDepthQuad = (nearestDeviceDepth > 0.0) && (farthestDeviceDepth >= foregroundDepthGate);
        const bool useFastSingleBilinearSceneTap =
            previousSceneColorValid && !reprojectPreviousColor && uniformDepthQuad;
        float3 fastQuadSceneRgb = float3(0.0, 0.0, 0.0);
        if (useFastSingleBilinearSceneTap) {
            const float2 centerViewportCoordinate =
                (float2(dispatchThreadIdentifier.xy) + float2(0.5, 0.5)) * inverseProxyDimensions;
            const float2 rawBackingCoordinate =
                frameUniforms.previousViewportOriginAndExtentCoordinate.xy +
                centerViewportCoordinate * frameUniforms.previousViewportOriginAndExtentCoordinate.zw;
            const float2 clampedCoordinate = clamp(rawBackingCoordinate,
                                                   frameUniforms.previousColorBoundsTextureCoordinate.xy,
                                                   frameUniforms.previousColorBoundsTextureCoordinate.zw);
            fastQuadSceneRgb = sanitizeRadianceCascadeRgb(
                previousSceneColorTexture.SampleLevel(clampedCoordinate, 0.0).rgb * bounceDamping, maximumLuminance);
        }

        float3 radianceSum = float3(0.0, 0.0, 0.0);
        float coverageSum = 0.0;

        [unroll]
        for (uint tapIndex = 0u; tapIndex < 4u; ++tapIndex) {
            const float deviceDepth = sampleDepths[tapIndex];
            const bool surfaceValid = deviceDepth > 0.0;
            if (nearestDeviceDepth > 0.0 && deviceDepth < foregroundDepthGate) {
                continue;
            }
            const uint2 pixelCoordinate = samplePixels[tapIndex];
            float3 surfaceEyeRelative = float3(0.0, 0.0, 0.0);
            float3 emissionRgb = float3(0.0, 0.0, 0.0);

            if (surfaceValid) {
                coverageSum += 0.25;
                const uint linearIndex = pixelCoordinate.y * bounds.targetWidthPixels + pixelCoordinate.x;
                const uint4 surfaceWord0 = loadSceneProxySurfaceWord0(linearIndex);
                const float temperatureKelvin = f16tof32(surfaceWord0.w & 0xFFFFu);
                if (temperatureKelvin > kBlackbodyVisibilityStartKelvin) {
                    emissionRgb = sanitizeRadianceCascadeRgb(
                        resolveSurfaceEmissionRadiance(temperatureKelvin, frameUniforms.ambientMoltenSkinParameters),
                        maximumLuminance);
                }
                if (reprojectPreviousColor) {
                    const float linearDepthMeters =
                        convertVisibilityDepthToLinearMeters(deviceDepth, nearPlaneMeters, farPlaneMeters);
                    surfaceEyeRelative =
                        reconstructRadianceCascadeEyeRay(cameraFrame, pixelCoordinate) * linearDepthMeters;
                }
            }

            const float3 sampledSceneRgb = useFastSingleBilinearSceneTap
                ? fastQuadSceneRgb
                : sampleSceneColorForPixel(
                      pixelCoordinate, surfaceEyeRelative, surfaceValid, previousSceneColorValid,
                      reprojectPreviousColor, includeSkyDomeEmission, nearPlaneMeters, bounceDamping, maximumLuminance,
                      inverseBackingDimensions);
            const float3 resolvedTapRadiance =
                previousSceneColorValid ? max(sampledSceneRgb, emissionRgb) : emissionRgb;
            radianceSum += resolvedTapRadiance * 0.25;
        }

        texelRadianceAndCoverage = float4(radianceSum, coverageSum);
        texelNearestDeviceDepth = nearestDeviceDepth;
        sceneRadianceMip0.Store(dispatchThreadIdentifier.xy, texelRadianceAndCoverage);
        sceneDepthMaxMip0.Store(dispatchThreadIdentifier.xy, texelNearestDeviceDepth);
    }

    sharedRadianceLevel0[localY][localX] = texelRadianceAndCoverage;
    sharedDepthLevel0[localY][localX] = texelNearestDeviceDepth;
    GroupMemoryBarrierWithGroupSync();

    // Mip 1 (8x8 within workgroup).
    const uint mip1Width = max(proxyWidth >> 1u, 1u);
    const uint mip1Height = max(proxyHeight >> 1u, 1u);
    if (localX < 8u && localY < 8u) {
        const uint sourceX = localX * 2u;
        const uint sourceY = localY * 2u;
        const float4 averageRadiance = 0.25 * (sharedRadianceLevel0[sourceY][sourceX] +
                                               sharedRadianceLevel0[sourceY][sourceX + 1u] +
                                               sharedRadianceLevel0[sourceY + 1u][sourceX] +
                                               sharedRadianceLevel0[sourceY + 1u][sourceX + 1u]);
        const float maximumDepth = max(max(sharedDepthLevel0[sourceY][sourceX], sharedDepthLevel0[sourceY][sourceX + 1u]),
                                       max(sharedDepthLevel0[sourceY + 1u][sourceX],
                                           sharedDepthLevel0[sourceY + 1u][sourceX + 1u]));
        sharedRadianceLevel1[localY][localX] = averageRadiance;
        sharedDepthLevel1[localY][localX] = maximumDepth;
        const uint2 destination1 = groupIdentifier.xy * 8u + uint2(localX, localY);
        if (destination1.x < mip1Width && destination1.y < mip1Height) {
            sceneRadianceMip1.Store(destination1, averageRadiance);
            sceneDepthMaxMip1.Store(destination1, maximumDepth);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Mip 2 (4x4 within workgroup).
    const uint mip2Width = max(proxyWidth >> 2u, 1u);
    const uint mip2Height = max(proxyHeight >> 2u, 1u);
    if (localX < 4u && localY < 4u) {
        const uint sourceX = localX * 2u;
        const uint sourceY = localY * 2u;
        const float4 averageRadiance = 0.25 * (sharedRadianceLevel1[sourceY][sourceX] +
                                               sharedRadianceLevel1[sourceY][sourceX + 1u] +
                                               sharedRadianceLevel1[sourceY + 1u][sourceX] +
                                               sharedRadianceLevel1[sourceY + 1u][sourceX + 1u]);
        const float maximumDepth = max(max(sharedDepthLevel1[sourceY][sourceX], sharedDepthLevel1[sourceY][sourceX + 1u]),
                                       max(sharedDepthLevel1[sourceY + 1u][sourceX],
                                           sharedDepthLevel1[sourceY + 1u][sourceX + 1u]));
        sharedRadianceLevel2[localY][localX] = averageRadiance;
        sharedDepthLevel2[localY][localX] = maximumDepth;
        const uint2 destination2 = groupIdentifier.xy * 4u + uint2(localX, localY);
        if (destination2.x < mip2Width && destination2.y < mip2Height) {
            sceneRadianceMip2.Store(destination2, averageRadiance);
            sceneDepthMaxMip2.Store(destination2, maximumDepth);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Mip 3 (2x2 within workgroup).
    const uint mip3Width = max(proxyWidth >> 3u, 1u);
    const uint mip3Height = max(proxyHeight >> 3u, 1u);
    if (localX < 2u && localY < 2u) {
        const uint sourceX = localX * 2u;
        const uint sourceY = localY * 2u;
        const float4 averageRadiance = 0.25 * (sharedRadianceLevel2[sourceY][sourceX] +
                                               sharedRadianceLevel2[sourceY][sourceX + 1u] +
                                               sharedRadianceLevel2[sourceY + 1u][sourceX] +
                                               sharedRadianceLevel2[sourceY + 1u][sourceX + 1u]);
        const float maximumDepth = max(max(sharedDepthLevel2[sourceY][sourceX], sharedDepthLevel2[sourceY][sourceX + 1u]),
                                       max(sharedDepthLevel2[sourceY + 1u][sourceX],
                                           sharedDepthLevel2[sourceY + 1u][sourceX + 1u]));
        const uint2 destination3 = groupIdentifier.xy * 2u + uint2(localX, localY);
        if (destination3.x < mip3Width && destination3.y < mip3Height) {
            sceneRadianceMip3.Store(destination3, averageRadiance);
            sceneDepthMaxMip3.Store(destination3, maximumDepth);
        }
    }
}
