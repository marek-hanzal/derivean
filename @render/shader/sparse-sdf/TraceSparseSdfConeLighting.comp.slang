// Band A Pass 3: Half-resolution (2x2 pixel block, 4x fewer threads) 3D SDF cone-traced soft contact shadows +
// 2-tap deep crevice ambient occlusion with in-group depth-aware cross-bilateral upsample into unused
// ResolvedSurfaceSample.word1.z bits [16..31] (zero extra VRAM, zero 3D texture reads inside DeferredSurfaceShading!).
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "sparse-sdf/SparseSdfConeTracing.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t2, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
#endif

groupshared float4 sharedConeLightingSample[64];

uint loadConePassDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

bool isConeLightingChannel(uint channelIdentifier) {
    return channelIdentifier == visibilityChannelSparseSignedDistanceField ||
           channelIdentifier == visibilityChannelThreeDimensionalSurfel;
}

bool tryLoadCloseConePixelDepth(uint2 localPixelCoordinate, uint2 viewportExtent, uint2 viewportOrigin,
                                uint targetWidth, uint targetHeight, float nearPlaneMeters, float farPlaneMeters,
                                out uint2 pixelCoordinateOut, out uint linearIndexOut, out uint depthBitsOut,
                                out float linearDepthMetersOut) {
    pixelCoordinateOut = uint2(0u, 0u);
    linearIndexOut = 0u;
    depthBitsOut = 0u;
    linearDepthMetersOut = 0.0;
    if (localPixelCoordinate.x >= viewportExtent.x || localPixelCoordinate.y >= viewportExtent.y) {
        return false;
    }
    const uint2 pixelCoordinate = localPixelCoordinate + viewportOrigin;
    if (pixelCoordinate.x >= targetWidth || pixelCoordinate.y >= targetHeight) {
        return false;
    }
    const uint linearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
    const uint depthBits = loadConePassDepthBits(linearIndex);
    if (depthBits == 0u) {
        return false;
    }
    const float linearDepthMeters =
        convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
    if (linearDepthMeters >= 36.0) {
        return false;
    }
    pixelCoordinateOut = pixelCoordinate;
    linearIndexOut = linearIndex;
    depthBitsOut = depthBits;
    linearDepthMetersOut = linearDepthMeters;
    return true;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint groupThreadIndex : SV_GroupIndex) {
    if ((gridUniforms.clipmapDimensionsAndCounts.w & 1u) == 0u) {
        return;
    }
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    const uint2 viewportOrigin = cameraFrame.targetAndViewportDimensions.zw;
    const uint targetWidth = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeight = cameraFrame.targetAndViewportDimensions.y;
    const uint2 halfExtent = (viewportExtent + uint2(1u, 1u)) >> 1u;
    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);

    float4 halfResolutionSample = float4(1.0, 1.0, 0.0, 0.0);
    const bool halfInBounds = threadIdentifier.x < halfExtent.x && threadIdentifier.y < halfExtent.y;
    if (halfInBounds) {
        // Select first valid < 36 m Channel 6/7 pixel in this 2x2 quad so silhouettes always get a representative tap.
        uint2 chosenPixelCoordinate = uint2(0u, 0u);
        uint chosenDepthBits = 0u;
        uint chosenNormalWord = 0u;
        float chosenLinearDepthMeters = 0.0;
        bool foundRepresentative = false;
        [unroll]
        for (uint offsetY = 0u; offsetY < 2u && !foundRepresentative; ++offsetY) {
            [unroll]
            for (uint offsetX = 0u; offsetX < 2u && !foundRepresentative; ++offsetX) {
                uint2 pixelCoordinate;
                uint linearIndex;
                uint depthBits;
                float linearDepthMeters;
                if (!tryLoadCloseConePixelDepth(threadIdentifier.xy * 2u + uint2(offsetX, offsetY), viewportExtent,
                                                viewportOrigin, targetWidth, targetHeight, nearPlaneMeters,
                                                farPlaneMeters, pixelCoordinate, linearIndex, depthBits,
                                                linearDepthMeters)) {
                    continue;
                }
                const uint4 word0 = resolvedSurfaceBuffer[linearIndex].word0;
                if (!isConeLightingChannel(unpackResolvedSampleChannelIdentifier(word0.w))) {
                    continue;
                }
                chosenPixelCoordinate = pixelCoordinate;
                chosenDepthBits = depthBits;
                chosenNormalWord = word0.x;
                chosenLinearDepthMeters = linearDepthMeters;
                foundRepresentative = true;
            }
        }

        if (foundRepresentative && chosenDepthBits != 0u) {
            const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(chosenPixelCoordinate, cameraFrame);
            const float3 surfaceOffsetFromEyeMeters = rayFrame.centerRay * chosenLinearDepthMeters;
            const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
            if (eyeDistanceMeters < 36.0) {
                const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
                const float3 surfacePointMeters =
                    surfaceOffsetFromEyeMeters + surfaceUniforms.localObserverAndSolarRadiusRadians.xyz;
                const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
                const float3 radialUpUnit = surfacePointMeters / surfaceRadiusMeters;
                const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
                const float3 surfaceNormalUnit = unpackOctahedralUnitNormalSnorm16(chosenNormalWord);
                const float3 hitChartPointMeters = reconstructChartCoordinatesFromEyeRelative(
                    surfaceOffsetFromEyeMeters, surfaceUniforms.eyeMetersAndRadius);

                const bool hasSolarDisc = surfaceUniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
                const float3 toSun = surfaceUniforms.localEclipseGeometry.sunCenterAndRadius.xyz - planetCenteredPosition;
                const float3 sunDirectionUnit =
                    hasSolarDisc ? normalize(toSun) : surfaceUniforms.localSunAndCellsPerSide.xyz;

                const float3 localEastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
                const float3 localSouthTangentUnit = cross(localEastTangentUnit, radialUpUnit);
                const float3 surfaceNormalChartUnit = float3(
                    dot(surfaceNormalUnit, localEastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
                    dot(surfaceNormalUnit, localSouthTangentUnit));
                const float3 sunDirectionChartUnit = float3(
                    dot(sunDirectionUnit, localEastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
                    dot(sunDirectionUnit, localSouthTangentUnit));

                float coneShadow = 1.0;
                if (dot(surfaceNormalUnit, sunDirectionUnit) > 0.0 && dot(radialUpUnit, sunDirectionUnit) > -0.02) {
                    coneShadow = evaluateSparseSdfConeSoftShadow(
                        gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, hitChartPointMeters,
                        surfaceNormalChartUnit, sunDirectionChartUnit, eyeDistanceMeters);
                }
                const float coneOcclusion = evaluateSparseSdfConeAmbientOcclusion(
                    gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, hitChartPointMeters,
                    surfaceNormalChartUnit, eyeDistanceMeters);
                halfResolutionSample = float4(coneShadow, coneOcclusion, chosenLinearDepthMeters, 1.0);
            }
        }
    }

    sharedConeLightingSample[groupThreadIndex] = halfResolutionSample;
    GroupMemoryBarrierWithGroupSync();

    if (!halfInBounds) {
        return;
    }
    const int groupThreadX = int(groupThreadIdentifier.x);
    const int groupThreadY = int(groupThreadIdentifier.y);
    [unroll]
    for (uint offsetY = 0u; offsetY < 2u; ++offsetY) {
        [unroll]
        for (uint offsetX = 0u; offsetX < 2u; ++offsetX) {
            uint2 unusedPixelCoordinate;
            uint linearIndex;
            uint unusedDepthBits;
            float pixelLinearDepthMeters;
            if (!tryLoadCloseConePixelDepth(threadIdentifier.xy * 2u + uint2(offsetX, offsetY), viewportExtent,
                                            viewportOrigin, targetWidth, targetHeight, nearPlaneMeters, farPlaneMeters,
                                            unusedPixelCoordinate, linearIndex, unusedDepthBits,
                                            pixelLinearDepthMeters)) {
                continue;
            }
            const uint channelWord = resolvedSurfaceBuffer[linearIndex].word0.w;
            if (!isConeLightingChannel(unpackResolvedSampleChannelIdentifier(channelWord))) {
                continue;
            }

            const int neighborX = clamp(groupThreadX + (offsetX == 0u ? -1 : 1), 0, 7);
            const int neighborY = clamp(groupThreadY + (offsetY == 0u ? -1 : 1), 0, 7);
            const float4 sample00 = sharedConeLightingSample[groupThreadY * 8 + groupThreadX];
            const float4 sample10 = sharedConeLightingSample[groupThreadY * 8 + neighborX];
            const float4 sample01 = sharedConeLightingSample[neighborY * 8 + groupThreadX];
            const float4 sample11 = sharedConeLightingSample[neighborY * 8 + neighborX];
            const float inverseDepthSigma = 1.0 / max(pixelLinearDepthMeters * 0.08, 0.25);

            const float weight00 = sample00.w * 9.0 * exp(-abs(pixelLinearDepthMeters - sample00.z) * inverseDepthSigma);
            const float weight10 = sample10.w * 3.0 * exp(-abs(pixelLinearDepthMeters - sample10.z) * inverseDepthSigma);
            const float weight01 = sample01.w * 3.0 * exp(-abs(pixelLinearDepthMeters - sample01.z) * inverseDepthSigma);
            const float weight11 = sample11.w * 1.0 * exp(-abs(pixelLinearDepthMeters - sample11.z) * inverseDepthSigma);
            const float weightSum = weight00 + weight10 + weight01 + weight11;
            const float2 resolvedCone =
                weightSum > 1.0e-5
                    ? ((sample00.xy * weight00 + sample10.xy * weight10 + sample01.xy * weight01 +
                        sample11.xy * weight11) /
                       weightSum)
                    : halfResolutionSample.xy;

            const uint shadowDeficit = uint(round(saturate(1.0 - resolvedCone.x) * 255.0)) & 0xFFu;
            const uint occlusionDeficit = uint(round(saturate(1.0 - resolvedCone.y) * 255.0)) & 0xFFu;
            const uint existingWord1Z = resolvedSurfaceBuffer[linearIndex].word1.z & 0xFFFFu;
            resolvedSurfaceBuffer[linearIndex].word1.z =
                existingWord1Z | (shadowDeficit << 16u) | (occlusionDeficit << 24u);
        }
    }
}
