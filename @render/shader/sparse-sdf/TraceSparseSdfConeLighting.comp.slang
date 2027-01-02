// Cohesive Band A Pass 3 compute shader (283 lines): half-resolution (2x2 pixel block, 4x fewer threads) 3D SDF
// cone-traced soft contact shadows + 2-tap deep crevice ambient occlusion with 10x10 apron depth-aware cross-bilateral
// upsample (zero 16 px tile seam) into unused ResolvedSurfaceSample.word1.z bits [16..31].
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "sparse-sdf/SparseSdfConeTracing.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/OctahedralNormalEncoding.slang"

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

static const float sparseSdfConeLightingCutoffMeters = 44.0;
static const float sparseSdfConeRepresentativeFallbackMeters = 56.0;

groupshared float4 sharedConeLightingSample[100];
groupshared uint sharedGroupHasCloseSample;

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
                                float maximumLinearDepthMeters, out uint2 pixelCoordinateOut, out uint linearIndexOut,
                                out uint depthBitsOut, out float linearDepthMetersOut) {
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
    if (linearDepthMeters >= maximumLinearDepthMeters) {
        return false;
    }
    pixelCoordinateOut = pixelCoordinate;
    linearIndexOut = linearIndex;
    depthBitsOut = depthBits;
    linearDepthMetersOut = linearDepthMeters;
    return true;
}

float4 evaluateHalfResolutionConeSample(int2 halfCoordinate, uint2 halfExtent, uint2 viewportExtent,
                                        uint2 viewportOrigin, uint targetWidth, uint targetHeight,
                                        float nearPlaneMeters, float farPlaneMeters) {
    if (halfCoordinate.x < 0 || halfCoordinate.y < 0 || halfCoordinate.x >= int(halfExtent.x) ||
        halfCoordinate.y >= int(halfExtent.y)) {
        return float4(1.0, 1.0, 0.0, 0.0);
    }
    // Prefer a < 44 m Channel 6/7 representative in this 2x2 quad; fall back to [44..56 m] neutral depth sample so
    // adjacent bilateral upsample neighbors never bleed foreground shadow/AO across the 44 m cutoff boundary.
    uint2 chosenPixelCoordinate = uint2(0u, 0u);
    uint chosenDepthBits = 0u;
    uint chosenNormalWord = 0u;
    bool chosenIsVegetationTuft = false;
    float chosenLinearDepthMeters = 0.0;
    bool foundRepresentative = false;
    bool foundCloseRepresentative = false;
    [unroll]
    for (uint offsetY = 0u; offsetY < 2u && !foundCloseRepresentative; ++offsetY) {
        [unroll]
        for (uint offsetX = 0u; offsetX < 2u && !foundCloseRepresentative; ++offsetX) {
            uint2 pixelCoordinate;
            uint linearIndex;
            uint depthBits;
            float linearDepthMeters;
            if (!tryLoadCloseConePixelDepth(uint2(halfCoordinate) * 2u + uint2(offsetX, offsetY), viewportExtent,
                                            viewportOrigin, targetWidth, targetHeight, nearPlaneMeters, farPlaneMeters,
                                            sparseSdfConeRepresentativeFallbackMeters, pixelCoordinate, linearIndex,
                                            depthBits, linearDepthMeters)) {
                continue;
            }
            const uint4 word0 = resolvedSurfaceBuffer[linearIndex].word0;
            const uint channelIdentifier = unpackResolvedSampleChannelIdentifier(word0.w);
            if (!isConeLightingChannel(channelIdentifier)) {
                continue;
            }
            const bool isClose = linearDepthMeters < sparseSdfConeLightingCutoffMeters;
            if (!foundRepresentative || isClose) {
                chosenPixelCoordinate = pixelCoordinate;
                chosenDepthBits = depthBits;
                chosenNormalWord = word0.x;
                chosenIsVegetationTuft = channelIdentifier == visibilityChannelThreeDimensionalSurfel &&
                                         (((word0.z >> 24u) & 0xFFu) > 127u);
                chosenLinearDepthMeters = linearDepthMeters;
                foundRepresentative = true;
                foundCloseRepresentative = isClose;
            }
        }
    }
    if (!foundRepresentative || chosenDepthBits == 0u) {
        return float4(1.0, 1.0, 0.0, 0.0);
    }

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(chosenPixelCoordinate, cameraFrame);
    const float3 surfaceOffsetFromEyeMeters = rayFrame.centerRay * chosenLinearDepthMeters;
    const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
    if (eyeDistanceMeters >= sparseSdfConeLightingCutoffMeters) {
        return float4(1.0, 1.0, chosenLinearDepthMeters, 1.0);
    }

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
    const float3 sunDirectionUnit = hasSolarDisc ? normalize(toSun) : surfaceUniforms.localSunAndCellsPerSide.xyz;

    float3 localEastTangentUnit;
    float3 localSouthTangentUnit;
    buildSafeChartCurvedTangentBasis(radialUpUnit, localEastTangentUnit, localSouthTangentUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, localEastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, localSouthTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, localEastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, localSouthTangentUnit));

    float coneShadow = 1.0;
    if ((dot(surfaceNormalUnit, sunDirectionUnit) > 0.0 || chosenIsVegetationTuft) &&
        dot(radialUpUnit, sunDirectionUnit) > -0.02) {
        coneShadow = evaluateSparseSdfConeSoftShadow(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, hitChartPointMeters, surfaceNormalChartUnit,
            sunDirectionChartUnit, eyeDistanceMeters);
    }
    const float3 occlusionNormalChartUnit = chosenIsVegetationTuft ? float3(0.0, 1.0, 0.0) : surfaceNormalChartUnit;
    const float coneOcclusion = evaluateSparseSdfConeAmbientOcclusion(
        gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, hitChartPointMeters, occlusionNormalChartUnit,
        eyeDistanceMeters);
    return float4(coneShadow, coneOcclusion, chosenLinearDepthMeters, 1.0);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID, uint groupThreadIndex : SV_GroupIndex) {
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

    if (groupThreadIndex == 0u) {
        sharedGroupHasCloseSample = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    const float4 halfResolutionSample = evaluateHalfResolutionConeSample(
        int2(threadIdentifier.xy), halfExtent, viewportExtent, viewportOrigin, targetWidth, targetHeight,
        nearPlaneMeters, farPlaneMeters);
    const int centerSharedX = int(groupThreadIdentifier.x) + 1;
    const int centerSharedY = int(groupThreadIdentifier.y) + 1;
    sharedConeLightingSample[centerSharedY * 10 + centerSharedX] = halfResolutionSample;
    if (halfResolutionSample.w > 0.5 && halfResolutionSample.z < sparseSdfConeLightingCutoffMeters) {
        uint unusedPrevious;
        InterlockedOr(sharedGroupHasCloseSample, 1u, unusedPrevious);
    }
    GroupMemoryBarrierWithGroupSync();

    if (sharedGroupHasCloseSample == 0u) {
        return;
    }
    if (groupThreadIndex < 36u) {
        int apronX = 0;
        int apronY = 0;
        if (groupThreadIndex < 10u) {
            apronX = int(groupThreadIndex);
            apronY = 0;
        } else if (groupThreadIndex < 20u) {
            apronX = int(groupThreadIndex - 10u);
            apronY = 9;
        } else if (groupThreadIndex < 28u) {
            apronX = 0;
            apronY = int(groupThreadIndex - 19u);
        } else {
            apronX = 9;
            apronY = int(groupThreadIndex - 27u);
        }
        const int2 apronHalfCoordinate = int2(groupIdentifier.xy * 8u) + int2(apronX - 1, apronY - 1);
        sharedConeLightingSample[apronY * 10 + apronX] = evaluateHalfResolutionConeSample(
            apronHalfCoordinate, halfExtent, viewportExtent, viewportOrigin, targetWidth, targetHeight, nearPlaneMeters,
            farPlaneMeters);
    }
    GroupMemoryBarrierWithGroupSync();

    if (threadIdentifier.x >= halfExtent.x || threadIdentifier.y >= halfExtent.y) {
        return;
    }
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
                                            sparseSdfConeLightingCutoffMeters, unusedPixelCoordinate, linearIndex,
                                            unusedDepthBits, pixelLinearDepthMeters)) {
                continue;
            }
            const uint channelWord = resolvedSurfaceBuffer[linearIndex].word0.w;
            if (!isConeLightingChannel(unpackResolvedSampleChannelIdentifier(channelWord))) {
                continue;
            }

            const int neighborSharedX = centerSharedX + (offsetX == 0u ? -1 : 1);
            const int neighborSharedY = centerSharedY + (offsetY == 0u ? -1 : 1);
            const float4 sample00 = sharedConeLightingSample[centerSharedY * 10 + centerSharedX];
            const float4 sample10 = sharedConeLightingSample[centerSharedY * 10 + neighborSharedX];
            const float4 sample01 = sharedConeLightingSample[neighborSharedY * 10 + centerSharedX];
            const float4 sample11 = sharedConeLightingSample[neighborSharedY * 10 + neighborSharedX];
            const float inverseDepthSigma = 1.0 / max(pixelLinearDepthMeters * 0.08, 0.25);

            const float weight00 = sample00.w * 9.0 * exp(-abs(pixelLinearDepthMeters - sample00.z) * inverseDepthSigma);
            const float weight10 = sample10.w * 3.0 * exp(-abs(pixelLinearDepthMeters - sample10.z) * inverseDepthSigma);
            const float weight01 = sample01.w * 3.0 * exp(-abs(pixelLinearDepthMeters - sample01.z) * inverseDepthSigma);
            const float weight11 = sample11.w * 1.0 * exp(-abs(pixelLinearDepthMeters - sample11.z) * inverseDepthSigma);
            const float weightSum = weight00 + weight10 + weight01 + weight11;
            const float neutralPriorWeight = 1.0e-2;
            const float2 resolvedCone =
                (sample00.xy * weight00 + sample10.xy * weight10 + sample01.xy * weight01 + sample11.xy * weight11 +
                 float2(1.0, 1.0) * neutralPriorWeight) /
                (weightSum + neutralPriorWeight);

            const uint shadowDeficit = uint(round(saturate(1.0 - resolvedCone.x) * 255.0)) & 0xFFu;
            const uint occlusionDeficit = uint(round(saturate(1.0 - resolvedCone.y) * 255.0)) & 0xFFu;
            const uint existingWord1Z = resolvedSurfaceBuffer[linearIndex].word1.z & 0xFFFFu;
            resolvedSurfaceBuffer[linearIndex].word1.z =
                existingWord1Z | (shadowDeficit << 16u) | (occlusionDeficit << 24u);
        }
    }
}
