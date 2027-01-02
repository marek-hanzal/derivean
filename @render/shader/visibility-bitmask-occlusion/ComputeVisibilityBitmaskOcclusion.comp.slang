// Cohesive compute shader (342 lines): Half-Resolution Screen-Space Visibility Bitmask Ambient Occlusion & 1-Bounce
// Indirect Micro-Bounce (Therrien, Levesque & Gilet, EGSR 2023 / arXiv:2301.11376; Jimenez et al. 2016; Jimenez 2014).
// Evaluates exact full-resolution surface pixels at 2x2 stride using a 32-bit uint cosine-weighted sector visibility
// bitmask with zero-trig algebraic slice projection, hierarchical depth mip caching, and dominant-occluder 1-bounce.
#include "visibility-bitmask-occlusion/VisibilityBitmaskOcclusionCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/CameraDisplayTransform.slang"

#ifdef DERIVEAN_DXIL
Sampler2D hierarchicalDepthPyramidTexture : register(t0, space0) : register(s0, space0);
Sampler2D previousSceneColorTexture : register(t1, space0) : register(s1, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t2, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t3, space0);
WTexture2D<float4> rawOcclusionAndBounceTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<VisibilityBitmaskOcclusionUniforms> occlusionUniforms : register(b1, space2);
#else
// SDL Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<VisibilityBitmaskOcclusionUniforms> occlusionUniforms;
[[vk::binding(0, 0)]] Sampler2D hierarchicalDepthPyramidTexture;
[[vk::binding(1, 0)]] Sampler2D previousSceneColorTexture;
[[vk::binding(2, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(3, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> rawOcclusionAndBounceTexture;
#endif

static const uint visibilityBitmaskSliceCount = 2u;
static const uint visibilityBitmaskStepsPerSide = 4u;

uint loadVisibilityBitmaskDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

uint loadVisibilityBitmaskSurfaceNormalWord(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex].word0.x;
#endif
}

float3 reconstructVisibilityBitmaskEyeRay(uint2 pixelCoordinate) {
    const float2 normalizedViewport =
        (float2(pixelCoordinate) + float2(0.5, 0.5) - cameraFrame.viewportOriginAndInverseSize.xy) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 clipPlaneOffset = float2(normalizedViewport.x * 2.0 - 1.0, 1.0 - normalizedViewport.y * 2.0);
    return cameraFrame.viewLookAndNearPlaneMeters.xyz +
           cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * clipPlaneOffset.x +
           cameraFrame.viewUpScaledAndReserved.xyz * clipPlaneOffset.y;
}

float3 sampleReprojectedPreviousBounceRadiance(float3 samplePositionEyeRelative, float nearPlaneMeters,
                                               float maximumBounceLuminance) {
    const float3 previousEyeRelative = samplePositionEyeRelative + occlusionUniforms.eyeDeltaAndWorldRadiusMeters.xyz;
    const float4 previousClipPosition = mul(occlusionUniforms.previousViewProjection, float4(previousEyeRelative, 1.0));
    if (previousClipPosition.w <= nearPlaneMeters) {
        return float3(0.0, 0.0, 0.0);
    }
    const float2 previousNormalizedDevice = previousClipPosition.xy * rcp(previousClipPosition.w);
    const float2 previousViewportCoordinate =
        float2(previousNormalizedDevice.x * 0.5 + 0.5, 0.5 - previousNormalizedDevice.y * 0.5);
    if (previousViewportCoordinate.x <= 0.002 || previousViewportCoordinate.x >= 0.998 ||
        previousViewportCoordinate.y <= 0.002 || previousViewportCoordinate.y >= 0.998) {
        return float3(0.0, 0.0, 0.0);
    }
    const float2 rawTextureCoordinate =
        occlusionUniforms.previousViewportOriginAndExtentCoordinate.xy +
        previousViewportCoordinate * occlusionUniforms.previousViewportOriginAndExtentCoordinate.zw;
    const float2 clampedTextureCoordinate = clamp(
        rawTextureCoordinate, occlusionUniforms.previousColorBoundsTextureCoordinate.xy,
        occlusionUniforms.previousColorBoundsTextureCoordinate.zw);
    const float3 sampledRadianceRgb = previousSceneColorTexture.SampleLevel(clampedTextureCoordinate, 0.0).rgb;
    return sanitizeVisibilityMicroBounceRadiance(sampledRadianceRgb, maximumBounceLuminance);
}

void evaluateDirectionalBitmaskMarch(
    int2 centerPixel, float2 sliceDirectionPixels, float sideSign, float clampSectorBelowHorizon,
    float screenRadiusPixels, float radialJitter, float3 centerEyeRay, float3 rayStepPerPixelX, float3 rayStepPerPixelY,
    float3 surfaceEyeRelative, float3 projectedNormalUnit, float3 sliceTangentUnit, float backShiftNormal,
    float backShiftTangent, float worldRadiusMeters, float maximumSampleDistanceSquared, float nearPlaneMeters,
    float farPlaneMeters, uint targetWidthPixels, float2 inverseTargetSize, float2 minimumSamplePixel,
    float2 maximumSamplePixel, bool hierarchicalDepthPyramidActive, float maximumHierarchicalDepthMipLevel,
    bool evaluateMicroBounce, float maximumBounceLuminance, inout uint sliceVisibilityBitmaskInOut,
    inout float3 sliceMicroBounceInOut
) {
    const float inverseStepsPerSide = 1.0 / float(visibilityBitmaskStepsPerSide);
    const float2 centerPixelFloat = float2(centerPixel);

    uint sideNewOccludedMask = 0u;
    uint dominantBitCount = 0u;
    int2 dominantSamplePixel = centerPixel;
    float3 dominantSamplePosition = surfaceEyeRelative;
    float3 dominantDeltaFront = float3(0.0, 0.0, 0.0);
    float dominantDistanceSquared = 0.0;

    [unroll]
    for (uint stepIndex = 0u; stepIndex < visibilityBitmaskStepsPerSide; ++stepIndex) {
        const float stepFraction = (float(stepIndex) + 0.30 + 0.70 * radialJitter) * inverseStepsPerSide;
        const float stepRadiusPixels =
            max(float(stepIndex) + 1.5, screenRadiusPixels * (0.04 + 0.96 * stepFraction * stepFraction));
        if (stepRadiusPixels > screenRadiusPixels + 0.5) {
            break;
        }
        const float2 candidatePixelFloat = clamp(
            centerPixelFloat + sliceDirectionPixels * (sideSign * stepRadiusPixels), minimumSamplePixel,
            maximumSamplePixel);
        const int2 samplePixel = int2(round(candidatePixelFloat));
        if (samplePixel.x == centerPixel.x && samplePixel.y == centerPixel.y) {
            continue;
        }

        float sampleDeviceDepth = 0.0;
        if (hierarchicalDepthPyramidActive) {
            const float mipLevel = min(
                stepRadiusPixels > 34.0 ? 3.0 : (stepRadiusPixels > 16.0 ? 2.0 : (stepRadiusPixels > 7.0 ? 1.0 : 0.0)),
                maximumHierarchicalDepthMipLevel);
            const float2 sampleTextureCoordinate = (float2(samplePixel) + float2(0.5, 0.5)) * inverseTargetSize;
            sampleDeviceDepth = hierarchicalDepthPyramidTexture.SampleLevel(sampleTextureCoordinate, mipLevel).r;
        } else {
            const uint sampleDepthBits =
                loadVisibilityBitmaskDepthBits(uint(samplePixel.y) * targetWidthPixels + uint(samplePixel.x));
            sampleDeviceDepth = asfloat(sampleDepthBits);
        }
        if (sampleDeviceDepth <= 0.0) {
            continue;
        }

        const float sampleLinearDepthMeters =
            convertVisibilityDepthToLinearMeters(sampleDeviceDepth, nearPlaneMeters, farPlaneMeters);
        const float2 pixelDelta = float2(samplePixel - centerPixel);
        const float3 sampleEyeRay = centerEyeRay + rayStepPerPixelX * pixelDelta.x + rayStepPerPixelY * pixelDelta.y;
        const float3 samplePositionEyeRelative = sampleEyeRay * sampleLinearDepthMeters;
        const float3 deltaFront = samplePositionEyeRelative - surfaceEyeRelative;
        const float distanceSquared = dot(deltaFront, deltaFront);
        if (distanceSquared <= 1.0e-6 || distanceSquared > maximumSampleDistanceSquared) {
            continue;
        }

        const uint sampleMask = evaluateThinOccluderSectorBitmask(
            deltaFront, projectedNormalUnit, sliceTangentUnit, backShiftNormal, backShiftTangent,
            clampSectorBelowHorizon);
        if (sampleMask == 0u) {
            continue;
        }
        const uint newlyOccludedBits = sampleMask & ~sliceVisibilityBitmaskInOut;
        sliceVisibilityBitmaskInOut |= sampleMask;
        sideNewOccludedMask |= newlyOccludedBits;

        if (evaluateMicroBounce && newlyOccludedBits != 0u) {
            const uint stepNewBitCount = countbits(newlyOccludedBits);
            if (stepNewBitCount > dominantBitCount) {
                dominantBitCount = stepNewBitCount;
                dominantSamplePixel = samplePixel;
                dominantSamplePosition = samplePositionEyeRelative;
                dominantDeltaFront = deltaFront;
                dominantDistanceSquared = distanceSquared;
            }
        }
    }

    // Hoist previous-frame reprojection & emitter-normal read out of the inner march loop (at most 1 tap per half-slice).
    if (evaluateMicroBounce && dominantBitCount > 0u && dominantDistanceSquared > 1.0e-6) {
        const uint sampleLinearIndex = uint(dominantSamplePixel.y) * targetWidthPixels + uint(dominantSamplePixel.x);
        const float3 sampleNormalUnit =
            unpackOctahedralUnitNormalSnorm16(loadVisibilityBitmaskSurfaceNormalWord(sampleLinearIndex));
        const float inverseSampleDistance = rsqrt(dominantDistanceSquared);
        const float sampleDistanceMeters = dominantDistanceSquared * inverseSampleDistance;
        const float emitterFacing = saturate(dot(sampleNormalUnit, -dominantDeltaFront * inverseSampleDistance));
        if (emitterFacing > 0.05) {
            const float3 previousSampleRadiance = sampleReprojectedPreviousBounceRadiance(
                dominantSamplePosition, nearPlaneMeters, maximumBounceLuminance);
            const float sectorFraction = float(countbits(sideNewOccludedMask)) * (1.0 / 32.0);
            const float bounceDistanceFade =
                1.0 - smoothstep(worldRadiusMeters * 0.65, worldRadiusMeters * 1.25, sampleDistanceMeters);
            sliceMicroBounceInOut += previousSampleRadiance * (sectorFraction * emitterFacing * bounceDistanceFade);
        }
    }
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const uint viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const uint viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const uint viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    const uint halfViewportWidthPixels = (viewportWidthPixels + 1u) >> 1u;
    const uint halfViewportHeightPixels = (viewportHeightPixels + 1u) >> 1u;

    if (threadIdentifier.x >= halfViewportWidthPixels || threadIdentifier.y >= halfViewportHeightPixels) {
        return;
    }

    const uint maximumViewportPixelX = min(viewportOriginX + viewportWidthPixels, targetWidthPixels) - 1u;
    const uint maximumViewportPixelY = min(viewportOriginY + viewportHeightPixels, targetHeightPixels) - 1u;
    const uint2 halfOutputCoordinate = threadIdentifier.xy;
    const uint2 pixelCoordinate = uint2(
        min(viewportOriginX + threadIdentifier.x * 2u, maximumViewportPixelX),
        min(viewportOriginY + threadIdentifier.y * 2u, maximumViewportPixelY));

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x;
    const uint depthBits = loadVisibilityBitmaskDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        rawOcclusionAndBounceTexture.Store(halfOutputCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
    const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
    const float linearDepthMeters =
        convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
    const float fadeStartMeters = max(occlusionUniforms.fadeAndScreenRadiusParameters.x, 4.0);
    const float fadeEndMeters = max(occlusionUniforms.fadeAndScreenRadiusParameters.y, fadeStartMeters + 1.0);
    const float distanceFade = 1.0 - smoothstep(fadeStartMeters, fadeEndMeters, linearDepthMeters);
    if (distanceFade <= 1.0e-3) {
        rawOcclusionAndBounceTexture.Store(halfOutputCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    const float3 centerEyeRay = reconstructVisibilityBitmaskEyeRay(pixelCoordinate);
    const float3 surfaceEyeRelative = centerEyeRay * linearDepthMeters;
    const float3 viewDirectionUnit = normalize(-centerEyeRay);
    const float3 surfaceNormalUnit =
        unpackOctahedralUnitNormalSnorm16(loadVisibilityBitmaskSurfaceNormalWord(pixelLinearIndex));

    const float worldRadiusMeters = max(occlusionUniforms.eyeDeltaAndWorldRadiusMeters.w, 0.35);
    const float maximumSampleDistance = worldRadiusMeters * 1.35;
    const float maximumSampleDistanceSquared = maximumSampleDistance * maximumSampleDistance;
    const float baseThicknessMeters = max(occlusionUniforms.thicknessAndBounceParameters.x, 0.05);
    const float thicknessDepthScale = max(occlusionUniforms.thicknessAndBounceParameters.y, 0.0);
    const float thicknessMeters = clamp(baseThicknessMeters + thicknessDepthScale * linearDepthMeters, 0.05, 1.8);

    const float tangentHalfVertical = max(length(cameraFrame.viewUpScaledAndReserved.xyz), 0.1);
    const float focalLengthPixels = 0.5 * float(viewportHeightPixels) / tangentHalfVertical;
    const float minimumScreenRadiusPixels = max(occlusionUniforms.fadeAndScreenRadiusParameters.z, 3.0);
    const float maximumScreenRadiusPixels = clamp(
        float(viewportHeightPixels) * max(occlusionUniforms.fadeAndScreenRadiusParameters.w, 0.04),
        minimumScreenRadiusPixels, 96.0);
    const float screenRadiusPixels = clamp(
        (worldRadiusMeters * focalLengthPixels) / max(linearDepthMeters, 0.25), minimumScreenRadiusPixels,
        maximumScreenRadiusPixels);

    const float3 rayStepPerPixelX =
        cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * (2.0 * cameraFrame.viewportOriginAndInverseSize.z);
    const float3 rayStepPerPixelY =
        cameraFrame.viewUpScaledAndReserved.xyz * (-2.0 * cameraFrame.viewportOriginAndInverseSize.w);
    const float3 cameraRightUnit = normalize(cameraFrame.viewRightScaledAndFarPlaneMeters.xyz);
    const float3 cameraUpUnit = normalize(cameraFrame.viewUpScaledAndReserved.xyz);

    const uint temporalFrameIndex = occlusionUniforms.flagsAndHierarchyInfo.z & 63u;
    const float temporalRotationOffset =
        (temporalFrameIndex != 0u) ? frac(0.6180339887 * float(temporalFrameIndex)) : 0.0;
    const float spatialAngleNoise = evaluateInterleavedGradientNoise(float2(halfOutputCoordinate) + float2(5.0, 11.0));
    const float baseSliceAngle = visibilityBitmaskHalfPi * frac(spatialAngleNoise + temporalRotationOffset);
    const float2 primarySliceDirection = float2(cos(baseSliceAngle), sin(baseSliceAngle));
    const float radialJitter = frac(
        evaluateInterleavedGradientNoise(float2(halfOutputCoordinate) + float2(23.0, 7.0)) +
        ((temporalFrameIndex != 0u) ? frac(0.7548776662 * float(temporalFrameIndex)) : 0.0));

    const int2 centerPixel = int2(pixelCoordinate);
    const float2 minimumSamplePixel = float2(float(viewportOriginX), float(viewportOriginY));
    const float2 maximumSamplePixel = float2(float(maximumViewportPixelX), float(maximumViewportPixelY));
    const float2 inverseTargetSize =
        float2(1.0 / float(max(targetWidthPixels, 1u)), 1.0 / float(max(targetHeightPixels, 1u)));

    const uint featureFlags = occlusionUniforms.flagsAndHierarchyInfo.x;
    const bool hierarchicalDepthPyramidActive = (featureFlags & visibilityBitmaskFlagHierarchicalDepthActive) != 0u;
    const float maximumHierarchicalDepthMipLevel = float(min(occlusionUniforms.flagsAndHierarchyInfo.y, 3u));
    const float microBounceIntensity = max(occlusionUniforms.thicknessAndBounceParameters.z, 0.0);
    const bool evaluateMicroBounce =
        ((featureFlags & visibilityBitmaskFlagPreviousColorValid) != 0u) &&
        ((featureFlags & visibilityBitmaskFlagMicroBounceEnabled) != 0u) && (microBounceIntensity > 1.0e-4);
    const float maximumBounceLuminance = occlusionUniforms.thicknessAndBounceParameters.w;

    float weightedVisibilitySum = 0.0;
    float3 weightedMicroBounceSum = float3(0.0, 0.0, 0.0);
    float sliceWeightSum = 0.0;

    [unroll]
    for (uint sliceIndex = 0u; sliceIndex < visibilityBitmaskSliceCount; ++sliceIndex) {
        const float2 sliceDirectionPixels =
            (sliceIndex == 0u) ? primarySliceDirection : float2(-primarySliceDirection.y, primarySliceDirection.x);
        const float3 screenSliceWorld =
            cameraRightUnit * sliceDirectionPixels.x - cameraUpUnit * sliceDirectionPixels.y;
        const float3 orthoRaw = screenSliceWorld - viewDirectionUnit * dot(screenSliceWorld, viewDirectionUnit);
        const float orthoLengthSquared = dot(orthoRaw, orthoRaw);
        if (orthoLengthSquared <= 1.0e-8) {
            continue;
        }
        const float3 sliceOrthoUnit = orthoRaw * rsqrt(orthoLengthSquared);
        const float3 planeNormalUnit = cross(viewDirectionUnit, sliceOrthoUnit);
        const float3 projectedNormal = surfaceNormalUnit - planeNormalUnit * dot(surfaceNormalUnit, planeNormalUnit);
        const float projectedNormalLength = length(projectedNormal);
        if (projectedNormalLength <= 1.0e-4) {
            continue;
        }
        float3 projectedNormalUnit = projectedNormal / projectedNormalLength;
        const float normalDotView = dot(projectedNormalUnit, viewDirectionUnit);
        if (normalDotView < 0.001) {
            projectedNormalUnit = normalize(projectedNormalUnit + viewDirectionUnit * (0.001 - normalDotView));
        }
        const float3 sliceTangentUnit = cross(planeNormalUnit, projectedNormalUnit);
        const float backShiftNormal = dot(viewDirectionUnit, projectedNormalUnit) * thicknessMeters;
        const float backShiftTangent = dot(viewDirectionUnit, sliceTangentUnit) * thicknessMeters;

        uint sliceVisibilityBitmask = 0u;
        float3 sliceMicroBounce = float3(0.0, 0.0, 0.0);
        evaluateDirectionalBitmaskMarch(
            centerPixel, sliceDirectionPixels, 1.0, 1.0, screenRadiusPixels, radialJitter, centerEyeRay,
            rayStepPerPixelX, rayStepPerPixelY, surfaceEyeRelative, projectedNormalUnit, sliceTangentUnit,
            backShiftNormal, backShiftTangent, worldRadiusMeters, maximumSampleDistanceSquared, nearPlaneMeters,
            farPlaneMeters, targetWidthPixels, inverseTargetSize, minimumSamplePixel, maximumSamplePixel,
            hierarchicalDepthPyramidActive, maximumHierarchicalDepthMipLevel, evaluateMicroBounce,
            maximumBounceLuminance, sliceVisibilityBitmask, sliceMicroBounce);
        evaluateDirectionalBitmaskMarch(
            centerPixel, sliceDirectionPixels, -1.0, 0.0, screenRadiusPixels, radialJitter, centerEyeRay,
            rayStepPerPixelX, rayStepPerPixelY, surfaceEyeRelative, projectedNormalUnit, sliceTangentUnit,
            backShiftNormal, backShiftTangent, worldRadiusMeters, maximumSampleDistanceSquared, nearPlaneMeters,
            farPlaneMeters, targetWidthPixels, inverseTargetSize, minimumSamplePixel, maximumSamplePixel,
            hierarchicalDepthPyramidActive, maximumHierarchicalDepthMipLevel, evaluateMicroBounce,
            maximumBounceLuminance, sliceVisibilityBitmask, sliceMicroBounce);

        const float sliceSkyVisibility = float(countbits(~sliceVisibilityBitmask)) * (1.0 / 32.0);
        weightedVisibilitySum += projectedNormalLength * sliceSkyVisibility;
        weightedMicroBounceSum += projectedNormalLength * sliceMicroBounce;
        sliceWeightSum += projectedNormalLength;
    }

    const float inverseSliceWeight = (sliceWeightSum > 1.0e-4) ? rcp(sliceWeightSum) : 0.0;
    const float rawSkyVisibility = (sliceWeightSum > 1.0e-4) ? saturate(weightedVisibilitySum * inverseSliceWeight) : 1.0;
    const float resolvedOcclusion = lerp(1.0, rawSkyVisibility, distanceFade);
    const float3 resolvedMicroBounce = sanitizeVisibilityMicroBounceRadiance(
        weightedMicroBounceSum * (inverseSliceWeight * microBounceIntensity * distanceFade), maximumBounceLuminance);
    rawOcclusionAndBounceTexture.Store(halfOutputCoordinate, float4(resolvedMicroBounce, resolvedOcclusion));
}
