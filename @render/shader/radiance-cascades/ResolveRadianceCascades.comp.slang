// Cohesive Pass 3 of Sannikov Radiance Cascades (295 lines): groupshared 4x4-probe-tile depth-and-normal bilateral
// cosine-hemisphere integrator resolving merged Cascade 0 (4x4 = 16 full-sphere octahedral directions per probe) into
// smooth, 100% noise-free linear HDR indirect irradiance (E / pi) over the active DRS viewport with 1-texel padding.
#include "radiance-cascades/RadianceCascadesCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D cascadeZeroAtlasTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t2, space0);
WTexture2D<float4> resolvedIrradianceTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<RadianceCascadesFrameUniforms> frameUniforms : register(b1, space2);
#else
// SDL Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<RadianceCascadesFrameUniforms> frameUniforms;
[[vk::binding(0, 0)]] Sampler2D cascadeZeroAtlasTexture;
[[vk::binding(1, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(2, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> resolvedIrradianceTexture;
#endif

struct SharedCascadeZeroProbeMetadata {
    float3 normalUnit;
    float linearDepthMeters;
};

groupshared SharedCascadeZeroProbeMetadata sharedProbeMetadata[16];
groupshared half4 sharedCascadeZeroTexels[256];
groupshared int2 sharedTileMinimumProbe;
groupshared uint sharedUseFastSharedTile;

uint loadResolveVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

uint loadResolveSurfaceNormalWord(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex].word0.x;
#endif
}

float2 computeViewportCoordinateForResolveTexel(uint2 resolveCoordinate, uint2 resolveDimensions,
                                                uint2 backingDimensions, uint2 viewportOrigin, uint2 viewportExtent,
                                                out uint2 clampedBackingPixelOut) {
    const float2 backingTextureCoordinate =
        (float2(resolveCoordinate) + float2(0.5, 0.5)) / float2(max(resolveDimensions, uint2(1u, 1u)));
    const uint2 rawBackingPixel = uint2(floor(saturate(backingTextureCoordinate) * float2(backingDimensions)));
    const uint2 maximumViewportPixel = min(viewportOrigin + viewportExtent, backingDimensions) - uint2(1u, 1u);
    clampedBackingPixelOut = clamp(rawBackingPixel, viewportOrigin, maximumViewportPixel);
    return (float2(clampedBackingPixelOut) + float2(0.5, 0.5) - float2(viewportOrigin)) /
           float2(max(viewportExtent, uint2(1u, 1u)));
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint2 resolveOrigin = frameUniforms.resolveDispatchBounds.xy;
    const uint2 resolveDispatchExtent = frameUniforms.resolveDispatchBounds.zw;
    const uint2 resolveDimensions = max(frameUniforms.baseProbeAndResolveDimensions.zw, uint2(1u, 1u));
    const uint2 baseProbeDimensions = max(frameUniforms.baseProbeAndResolveDimensions.xy, uint2(1u, 1u));
    const uint2 atlasDimensions = max(frameUniforms.sceneProxyAndAtlasDimensions.zw, uint2(1u, 1u));
    const uint2 backingDimensions = max(cameraFrame.targetAndViewportDimensions.xy, uint2(1u, 1u));
    const uint2 viewportOrigin = cameraFrame.targetAndViewportDimensions.zw;
    const uint2 viewportExtent = max(cameraFrame.viewportExtentAndReserved.xy, uint2(1u, 1u));
    const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
    const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
    const float2 inverseAtlasDimensions = float2(rcp(float(atlasDimensions.x)), rcp(float(atlasDimensions.y)));

    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    const int2 maximumProbeCoordinate = int2(baseProbeDimensions) - int2(1, 1);

    // Determine the exact Cascade-0 probe range spanned by this 8x8 resolve workgroup; cache into 2 KiB SRAM if <= 4x4.
    if (localLinearIndex == 0u) {
        const uint2 groupMinimumResolve =
            min(resolveOrigin + groupIdentifier.xy * 8u, resolveDimensions - uint2(1u, 1u));
        const uint2 groupMaximumResolve =
            min(resolveOrigin + groupIdentifier.xy * 8u + uint2(7u, 7u), resolveDimensions - uint2(1u, 1u));
        uint2 unusedMinimumPixel = uint2(0u, 0u);
        uint2 unusedMaximumPixel = uint2(0u, 0u);
        const float2 minimumViewportCoordinate = computeViewportCoordinateForResolveTexel(
            groupMinimumResolve, resolveDimensions, backingDimensions, viewportOrigin, viewportExtent,
            unusedMinimumPixel);
        const float2 maximumViewportCoordinate = computeViewportCoordinateForResolveTexel(
            groupMaximumResolve, resolveDimensions, backingDimensions, viewportOrigin, viewportExtent,
            unusedMaximumPixel);
        const int2 minimumProbe = clamp(int2(floor(minimumViewportCoordinate * float2(baseProbeDimensions) - float2(0.5, 0.5))),
                                        int2(0, 0), maximumProbeCoordinate);
        const int2 maximumProbe =
            clamp(int2(floor(maximumViewportCoordinate * float2(baseProbeDimensions) - float2(0.5, 0.5))) + int2(1, 1),
                  int2(0, 0), maximumProbeCoordinate);
        sharedTileMinimumProbe = minimumProbe;
        sharedUseFastSharedTile =
            ((maximumProbe.x - minimumProbe.x) < 4 && (maximumProbe.y - minimumProbe.y) < 4) ? 1u : 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    if (sharedUseFastSharedTile != 0u) {
        if (localLinearIndex < 16u) {
            const int2 probeCoordinate =
                clamp(sharedTileMinimumProbe + int2(int(localLinearIndex & 3u), int(localLinearIndex >> 2u)),
                      int2(0, 0), maximumProbeCoordinate);
            const uint2 probePixel =
                resolveRadianceProbePixelCoordinate(uint2(probeCoordinate), baseProbeDimensions, cameraFrame);
            const uint probeLinearIndex = probePixel.y * backingDimensions.x + probePixel.x;
            const uint probeDepthBits = loadResolveVisibilityDepthBits(probeLinearIndex);
            SharedCascadeZeroProbeMetadata metadata;
            if (probeDepthBits != 0u) {
                metadata.linearDepthMeters =
                    convertVisibilityDepthToLinearMeters(asfloat(probeDepthBits), nearPlaneMeters, farPlaneMeters);
                metadata.normalUnit = unpackOctahedralUnitNormalSnorm16(loadResolveSurfaceNormalWord(probeLinearIndex));
            } else {
                metadata.linearDepthMeters = -1.0;
                metadata.normalUnit = float3(0.0, 1.0, 0.0);
            }
            sharedProbeMetadata[localLinearIndex] = metadata;
        }
        [unroll]
        for (uint loadStep = 0u; loadStep < 4u; ++loadStep) {
            const uint entryIndex = localLinearIndex + loadStep * 64u;
            const uint probeSlot = entryIndex >> 4u;
            const uint directionIndex = entryIndex & 15u;
            const int2 probeCoordinate =
                clamp(sharedTileMinimumProbe + int2(int(probeSlot & 3u), int(probeSlot >> 2u)), int2(0, 0),
                      maximumProbeCoordinate);
            const uint2 texelCoordinate =
                uint2(probeCoordinate) * radianceCascadeBaseAngularDimension +
                uint2(directionIndex & 3u, directionIndex >> 2u);
            const float2 sampleTextureCoordinate = (float2(texelCoordinate) + float2(0.5, 0.5)) * inverseAtlasDimensions;
            sharedCascadeZeroTexels[entryIndex] = half4(cascadeZeroAtlasTexture.SampleLevel(sampleTextureCoordinate, 0.0));
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (dispatchThreadIdentifier.x >= resolveDispatchExtent.x || dispatchThreadIdentifier.y >= resolveDispatchExtent.y) {
        return;
    }
    const uint2 resolveCoordinate = resolveOrigin + dispatchThreadIdentifier.xy;
    if (resolveCoordinate.x >= resolveDimensions.x || resolveCoordinate.y >= resolveDimensions.y) {
        return;
    }

    uint2 pixelCoordinate = uint2(0u, 0u);
    const float2 viewportCoordinate = computeViewportCoordinateForResolveTexel(
        resolveCoordinate, resolveDimensions, backingDimensions, viewportOrigin, viewportExtent, pixelCoordinate);
    const uint pixelLinearIndex = pixelCoordinate.y * backingDimensions.x + pixelCoordinate.x;
    const uint pixelDepthBits = loadResolveVisibilityDepthBits(pixelLinearIndex);
    if (pixelDepthBits == 0u) {
        resolvedIrradianceTexture.Store(resolveCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    const float pixelLinearDepthMeters =
        convertVisibilityDepthToLinearMeters(asfloat(pixelDepthBits), nearPlaneMeters, farPlaneMeters);
    const float fadeStartMeters = max(frameUniforms.radianceGainAndFadeParameters.z, 10.0);
    const float fadeEndMeters = max(frameUniforms.radianceGainAndFadeParameters.w, fadeStartMeters + 1.0);
    const float distanceFade = 1.0 - smoothstep(fadeStartMeters, fadeEndMeters, pixelLinearDepthMeters);
    if (distanceFade <= 1.0e-4) {
        resolvedIrradianceTexture.Store(resolveCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    const float3 pixelNormalUnit = unpackOctahedralUnitNormalSnorm16(loadResolveSurfaceNormalWord(pixelLinearIndex));
    const float2 probeCoordinateFloat = viewportCoordinate * float2(baseProbeDimensions) - float2(0.5, 0.5);
    const int2 baseProbe = clamp(int2(floor(probeCoordinateFloat)), int2(0, 0), maximumProbeCoordinate);
    const float2 blend = saturate(probeCoordinateFloat - float2(baseProbe));
    const float spatialWeights[4] = {
        (1.0 - blend.x) * (1.0 - blend.y),
        blend.x * (1.0 - blend.y),
        (1.0 - blend.x) * blend.y,
        blend.x * blend.y,
    };
    static const int2 probeOffsets[4] = {int2(0, 0), int2(1, 0), int2(0, 1), int2(1, 1)};

    const float inverseDepthSigma = rcp(max(pixelLinearDepthMeters * 0.08, 0.25));
    float cornerWeights[4] = {0.0, 0.0, 0.0, 0.0};
    int2 cornerProbes[4];
    float totalCornerWeight = 0.0;
    float bestFallbackScore = -1.0;
    uint bestFallbackCorner = 0u;

    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 4u; ++cornerIndex) {
        const int2 probeCoordinate = clamp(baseProbe + probeOffsets[cornerIndex], int2(0, 0), maximumProbeCoordinate);
        cornerProbes[cornerIndex] = probeCoordinate;
        float probeDepthMeters = -1.0;
        float3 probeNormalUnit = float3(0.0, 1.0, 0.0);
        if (sharedUseFastSharedTile != 0u) {
            const int2 localProbe = probeCoordinate - sharedTileMinimumProbe;
            const SharedCascadeZeroProbeMetadata metadata =
                sharedProbeMetadata[uint(localProbe.y) * 4u + uint(localProbe.x)];
            probeDepthMeters = metadata.linearDepthMeters;
            probeNormalUnit = metadata.normalUnit;
        } else {
            const uint2 probePixel =
                resolveRadianceProbePixelCoordinate(uint2(probeCoordinate), baseProbeDimensions, cameraFrame);
            const uint probeLinearIndex = probePixel.y * backingDimensions.x + probePixel.x;
            const uint probeDepthBits = loadResolveVisibilityDepthBits(probeLinearIndex);
            if (probeDepthBits != 0u) {
                probeDepthMeters =
                    convertVisibilityDepthToLinearMeters(asfloat(probeDepthBits), nearPlaneMeters, farPlaneMeters);
                probeNormalUnit = unpackOctahedralUnitNormalSnorm16(loadResolveSurfaceNormalWord(probeLinearIndex));
            }
        }
        if (probeDepthMeters <= 0.0) {
            continue;
        }
        const float normalizedDepthDifference = abs(probeDepthMeters - pixelLinearDepthMeters) * inverseDepthSigma;
        const float depthWeight = rcp(1.0 + 12.0 * normalizedDepthDifference * normalizedDepthDifference);
        const float normalAlignment = saturate(dot(pixelNormalUnit, probeNormalUnit));
        const float normalWeight = normalAlignment * normalAlignment;
        const float fallbackScore = depthWeight * normalWeight;
        if (fallbackScore > bestFallbackScore) {
            bestFallbackScore = fallbackScore;
            bestFallbackCorner = cornerIndex;
        }
        const float combinedWeight = spatialWeights[cornerIndex] * depthWeight * normalWeight;
        cornerWeights[cornerIndex] = combinedWeight;
        totalCornerWeight += combinedWeight;
    }

    if (totalCornerWeight <= 1.0e-5) {
        if (bestFallbackScore <= 1.0e-3) {
            resolvedIrradianceTexture.Store(resolveCoordinate, float4(0.0, 0.0, 0.0, 1.0));
            return;
        }
        cornerWeights[bestFallbackCorner] = 1.0;
        totalCornerWeight = 1.0;
    }
    const float inverseTotalCornerWeight = rcp(totalCornerWeight);
    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 4u; ++cornerIndex) {
        cornerWeights[cornerIndex] *= inverseTotalCornerWeight;
    }

    // Cosine-weighted hemispherical integration across the 4x4 full-sphere Cascade-0 directions.
    // Normalizing by sum(max(N.omega, 0) * dOmega) outputs exact E / pi (white-furnace conserving for L_o = albedo * E/pi).
    float3 irradianceSumRgb = float3(0.0, 0.0, 0.0);
    float visibilitySum = 0.0;
    float cosineWeightSum = 0.0;

    [unroll]
    for (uint directionIndex = 0u; directionIndex < radianceCascadeBaseDirectionCount; ++directionIndex) {
        const uint2 angularCoordinate = uint2(directionIndex & 3u, directionIndex >> 2u);
        float solidAngleWeight = 1.0;
        const float3 directionUnit = decodeRadianceCascadeOctahedralDirection(
            angularCoordinate, radianceCascadeBaseAngularDimension, solidAngleWeight);
        const float cosineTerm = dot(pixelNormalUnit, directionUnit);
        if (cosineTerm <= 0.0) {
            continue;
        }
        const float hemisphereWeight = cosineTerm * solidAngleWeight;

        half4 blendedRadianceAndTransmittance = half4(0.0h, 0.0h, 0.0h, 0.0h);
        [unroll]
        for (uint cornerIndex = 0u; cornerIndex < 4u; ++cornerIndex) {
            const float cornerWeight = cornerWeights[cornerIndex];
            if (cornerWeight <= 1.0e-4) {
                continue;
            }
            half4 sampleTexel = half4(0.0h, 0.0h, 0.0h, 0.0h);
            if (sharedUseFastSharedTile != 0u) {
                const int2 localProbe = cornerProbes[cornerIndex] - sharedTileMinimumProbe;
                const uint probeSlot = uint(localProbe.y) * 4u + uint(localProbe.x);
                sampleTexel = sharedCascadeZeroTexels[probeSlot * 16u + directionIndex];
            } else {
                const uint2 texelCoordinate =
                    uint2(cornerProbes[cornerIndex]) * radianceCascadeBaseAngularDimension + angularCoordinate;
                sampleTexel = half4(cascadeZeroAtlasTexture.SampleLevel(
                    (float2(texelCoordinate) + float2(0.5, 0.5)) * inverseAtlasDimensions, 0.0));
            }
            blendedRadianceAndTransmittance += sampleTexel * half(cornerWeight);
        }

        irradianceSumRgb += float3(blendedRadianceAndTransmittance.rgb) * hemisphereWeight;
        visibilitySum += float(blendedRadianceAndTransmittance.a) * hemisphereWeight;
        cosineWeightSum += hemisphereWeight;
    }

    const float indirectGain = max(frameUniforms.radianceGainAndFadeParameters.x, 0.0);
    const float maximumLuminance = frameUniforms.radianceGainAndFadeParameters.y;
    const float inverseCosineWeight = (cosineWeightSum > 1.0e-5) ? rcp(cosineWeightSum) : 0.0;
    const float3 resolvedIrradianceOverPi = sanitizeRadianceCascadeRgb(
        irradianceSumRgb * (inverseCosineWeight * indirectGain * distanceFade), maximumLuminance);
    const float resolvedVisibility =
        (cosineWeightSum > 1.0e-5) ? lerp(1.0, saturate(visibilitySum * inverseCosineWeight), distanceFade) : 1.0;
    resolvedIrradianceTexture.Store(resolveCoordinate, float4(resolvedIrradianceOverPi, resolvedVisibility));
}
