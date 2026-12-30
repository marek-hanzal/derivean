// Full-resolution linear HDR Temporal Antialiasing resolve pass using an 8x8 -> 10x10 groupshared tile cache,
// 3x3 foreground-dilated exact motion vectors from unified visibilityDepthBuffer, 4-tap half-resolution depth
// disocclusion rejection, 5-tap Catmull-Rom history resampling, Karis luminance tone-weighting, and 3x3+cross YCoCg
// variance clipping (Karis 2014; Salvi 2016; Jimenez et al. 2016; docs/credits.md).
#include "temporal-antialiasing/TemporalAntialiasingCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D currentSceneColorTexture : register(t0, space0) : register(s0, space0);
Sampler2D previousHistoryColorTexture : register(t1, space0) : register(s1, space0);
Sampler2D previousHalfResolutionLinearDepthTexture : register(t2, space0) : register(s2, space0);
Sampler2D postOpaqueDepthTexture : register(t3, space0) : register(s3, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t4, space0);
WTexture2D<float4> resolvedHistoryColorOutputTexture : register(u0, space1);
ConstantBuffer<TemporalAntialiasingFrameUniforms> frameUniforms : register(b0, space2);
#else
// SDL Metal compute ABI binds uniforms first, then readonly storage buffers; sampled textures before writable textures.
ConstantBuffer<TemporalAntialiasingFrameUniforms> frameUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
Sampler2D currentSceneColorTexture;
Sampler2D previousHistoryColorTexture;
Sampler2D previousHalfResolutionLinearDepthTexture;
Sampler2D postOpaqueDepthTexture;
WTexture2D<float4> resolvedHistoryColorOutputTexture;
#endif

groupshared float3 sharedTileLinearRadiance[10][10];
groupshared float sharedTileDeviceDepth[10][10];

float loadResolveCombinedDeviceDepth(uint2 pixelCoordinate, float2 sampleCoordinate) {
    const uint depthSourceFlags = frameUniforms.temporalFlagsAndCounters.z;
    if (depthSourceFlags == 0u) {
        return 0.0;
    }
    float deviceDepth = 0.0;
    if ((depthSourceFlags & temporalDepthSourceVisibilityBufferBit) != 0u) {
        const uint targetWidth = max(frameUniforms.targetAndViewportDimensions.x, 1u);
        const uint linearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
#ifdef DERIVEAN_DXIL
        const uint depthBits = visibilityDepthBuffer.Load(linearIndex * 4u);
#else
        const uint depthBits = visibilityDepthBuffer[linearIndex];
#endif
        deviceDepth = asfloat(depthBits);
    }
    if ((depthSourceFlags & temporalDepthSourcePostOpaqueTextureBit) != 0u) {
        deviceDepth = max(deviceDepth, postOpaqueDepthTexture.SampleLevel(sampleCoordinate, 0.0).r);
    }
    return deviceDepth;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const int2 viewportOrigin = int2(frameUniforms.targetAndViewportDimensions.zw);
    const int2 viewportExtent = int2(frameUniforms.viewportAndHalfResolutionDimensions.xy);
    const int2 targetSize = int2(frameUniforms.targetAndViewportDimensions.xy);
    const int2 viewportMaximumPixel = min(viewportOrigin + viewportExtent - int2(1, 1), targetSize - int2(1, 1));
    const float2 inverseTargetDimensions = frameUniforms.subPixelJitterNormalizedDeviceAndInverseTargetSize.zw;

    // Workgroup-uniform fast clear for sub-viewport exterior tiles (zero extra workgroups in full-window 3D play).
    const int2 groupMinimumPixel = int2(groupIdentifier.xy * 8u);
    const int2 groupMaximumPixel = groupMinimumPixel + int2(7, 7);
    const bool groupIntersectsViewport =
        groupMaximumPixel.x >= viewportOrigin.x && groupMaximumPixel.y >= viewportOrigin.y &&
        groupMinimumPixel.x <= viewportMaximumPixel.x && groupMinimumPixel.y <= viewportMaximumPixel.y;
    if (!groupIntersectsViewport) {
        const uint2 exteriorPixel = threadIdentifier.xy;
        if (exteriorPixel.x < frameUniforms.targetAndViewportDimensions.x &&
            exteriorPixel.y < frameUniforms.targetAndViewportDimensions.y) {
            resolvedHistoryColorOutputTexture.Store(exteriorPixel, float4(0.0, 0.0, 0.0, 1.0));
        }
        return;
    }

    // Cooperatively load the 10x10 neighborhood tile of linear HDR color and combined reversed-Z depth.
    const int2 tileOriginPixel = groupMinimumPixel - int2(1, 1);
    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    for (uint sampleIndex = localLinearIndex; sampleIndex < 100u; sampleIndex += 64u) {
        const uint tileRow = sampleIndex / 10u;
        const uint tileColumn = sampleIndex - tileRow * 10u;
        const int2 clampedPixel =
            clamp(tileOriginPixel + int2(int(tileColumn), int(tileRow)), viewportOrigin, viewportMaximumPixel);
        const float2 sampleCoordinate = (float2(clampedPixel) + float2(0.5, 0.5)) * inverseTargetDimensions;
        sharedTileLinearRadiance[tileRow][tileColumn] =
            sanitizeTemporalLinearRadiance(currentSceneColorTexture.SampleLevel(sampleCoordinate, 0.0).rgb);
        sharedTileDeviceDepth[tileRow][tileColumn] =
            loadResolveCombinedDeviceDepth(uint2(clampedPixel), sampleCoordinate);
    }

    GroupMemoryBarrierWithGroupSync();

    const uint2 pixelCoordinate = threadIdentifier.xy;
    if (pixelCoordinate.x >= frameUniforms.targetAndViewportDimensions.x ||
        pixelCoordinate.y >= frameUniforms.targetAndViewportDimensions.y) {
        return;
    }
    const uint2 viewportOriginUnsigned = frameUniforms.targetAndViewportDimensions.zw;
    const uint2 viewportExclusiveEndUnsigned =
        viewportOriginUnsigned + frameUniforms.viewportAndHalfResolutionDimensions.xy;
    if (any(pixelCoordinate < viewportOriginUnsigned) || any(pixelCoordinate >= viewportExclusiveEndUnsigned)) {
        resolvedHistoryColorOutputTexture.Store(pixelCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    const uint localColumn = groupThreadIdentifier.x + 1u;
    const uint localRow = groupThreadIdentifier.y + 1u;
    const float3 centerLinearRadiance = sharedTileLinearRadiance[localRow][localColumn];

    // Frame 0 / history reset outputs the exact unjittered linear HDR frame without temporal blending.
    if (frameUniforms.temporalFlagsAndCounters.x != 0u) {
        resolvedHistoryColorOutputTexture.Store(pixelCoordinate, float4(centerLinearRadiance, 1.0));
        return;
    }

    // 3x3 neighborhood Karis-weighted YCoCg moments (Salvi 2016) + 3x3 closest-depth foreground velocity dilation.
    float3 moment1Box = float3(0.0, 0.0, 0.0);
    float3 moment2Box = float3(0.0, 0.0, 0.0);
    float3 moment1Cross = float3(0.0, 0.0, 0.0);
    float3 moment2Cross = float3(0.0, 0.0, 0.0);
    float3 centerYCoCg = float3(0.0, 0.0, 0.0);

    float closestDeviceDepth = sharedTileDeviceDepth[localRow][localColumn];
    int2 closestDepthOffset = int2(0, 0);

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const uint tileRow = uint(int(localRow) + offsetY);
            const uint tileColumn = uint(int(localColumn) + offsetX);
            const float sampleDepth = sharedTileDeviceDepth[tileRow][tileColumn];
            if (sampleDepth > closestDeviceDepth) {
                closestDeviceDepth = sampleDepth;
                closestDepthOffset = int2(offsetX, offsetY);
            }
            const float3 sampleYCoCg = convertRgbToYCoCg(compressLinearRadianceKaris(sharedTileLinearRadiance[tileRow][tileColumn]));
            moment1Box += sampleYCoCg;
            moment2Box += sampleYCoCg * sampleYCoCg;
            if (offsetX == 0 || offsetY == 0) {
                moment1Cross += sampleYCoCg;
                moment2Cross += sampleYCoCg * sampleYCoCg;
                if (offsetX == 0 && offsetY == 0) {
                    centerYCoCg = sampleYCoCg;
                }
            }
        }
    }

    const float centerDeviceDepth = sharedTileDeviceDepth[localRow][localColumn];
    const float nearPlaneMeters = max(frameUniforms.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(frameUniforms.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const bool centerIsSky = centerDeviceDepth <= 1.0e-7;
    const float centerLinearDepthMeters =
        centerIsSky ? 0.0 : convertTemporalReversedZToLinearDepthMeters(centerDeviceDepth, nearPlaneMeters, farPlaneMeters);
    const float closestLinearDepthMeters =
        closestDeviceDepth <= 1.0e-7
            ? 0.0
            : convertTemporalReversedZToLinearDepthMeters(closestDeviceDepth, nearPlaneMeters, farPlaneMeters);

    // Dilate foreground velocity strictly within the same surface depth layer so background and sky pixels adjacent
    // to moving foreground rock silhouettes retain exact own-layer velocity and clean disocclusion rejection.
    const bool useDilatedForegroundPixel =
        !centerIsSky && closestDeviceDepth > 1.0e-7 && centerLinearDepthMeters <= closestLinearDepthMeters * 1.15;
    const int2 velocitySourcePixelSigned =
        useDilatedForegroundPixel ? clamp(int2(pixelCoordinate) + closestDepthOffset, viewportOrigin, viewportMaximumPixel)
                                  : int2(pixelCoordinate);
    const float velocitySourceDepth = useDilatedForegroundPixel ? closestDeviceDepth : centerDeviceDepth;
    const TemporalMotionEvaluation pixelMotion =
        evaluateTemporalPixelMotion(uint2(velocitySourcePixelSigned), velocitySourceDepth, frameUniforms);

    const float2 currentTargetCoordinate = (float2(pixelCoordinate) + float2(0.5, 0.5)) * inverseTargetDimensions;
    const float2 historyTargetCoordinate = currentTargetCoordinate + pixelMotion.velocityTargetSpace;
    const float2 viewportMinimumCoordinate = (float2(viewportOrigin) + float2(0.5, 0.5)) * inverseTargetDimensions;
    const float2 viewportMaximumCoordinate = (float2(viewportMaximumPixel) + float2(0.5, 0.5)) * inverseTargetDimensions;
    const bool historyInsideViewport = all(historyTargetCoordinate >= viewportMinimumCoordinate - inverseTargetDimensions) &&
                                       all(historyTargetCoordinate <= viewportMaximumCoordinate + inverseTargetDimensions) &&
                                       pixelMotion.previousInViewportBounds;

    TemporalMotionEvaluation centerDisocclusionQuery = pixelMotion;
    centerDisocclusionQuery.previousTargetCoordinate = historyTargetCoordinate;
    centerDisocclusionQuery.previousInViewportBounds = historyInsideViewport;
    const float depthConfidence =
        evaluateDepthDisocclusionConfidence(previousHalfResolutionLinearDepthTexture, centerDisocclusionQuery, frameUniforms);

    if (!historyInsideViewport || depthConfidence <= 1.0e-3) {
        resolvedHistoryColorOutputTexture.Store(pixelCoordinate, float4(centerLinearRadiance, 1.0));
        return;
    }

    const float2 targetDimensions = float2(frameUniforms.targetAndViewportDimensions.xy);
    const float3 historyLinearRadiance = sampleHistoryCatmullRom5Tap(
        previousHistoryColorTexture, historyTargetCoordinate, targetDimensions, inverseTargetDimensions,
        viewportMinimumCoordinate, viewportMaximumCoordinate);
    const float3 historyYCoCg = convertRgbToYCoCg(compressLinearRadianceKaris(historyLinearRadiance));

    // Rounded variance box combining 3x3 full neighborhood and 5-tap cross (Karis 2014; Salvi 2016).
    const float3 meanBox = moment1Box * (1.0 / 9.0);
    const float3 sigmaBox = sqrt(max(moment2Box * (1.0 / 9.0) - meanBox * meanBox, float3(0.0, 0.0, 0.0)));
    const float3 meanCross = moment1Cross * (1.0 / 5.0);
    const float3 sigmaCross = sqrt(max(moment2Cross * (1.0 / 5.0) - meanCross * meanCross, float3(0.0, 0.0, 0.0)));
    const float3 combinedMean = 0.5 * (meanBox + meanCross);
    const float3 combinedSigma = 0.5 * (sigmaBox + sigmaCross);

    const float motionSpeedPixels = length(pixelMotion.velocityTargetSpace * targetDimensions);
    const float motionFactor = saturate(motionSpeedPixels * 0.25);
    const float varianceGamma = lerp(frameUniforms.resolveTuningParameters.x, frameUniforms.resolveTuningParameters.y,
                                     max(motionFactor, 1.0 - depthConfidence));
    const float3 varianceMinimum = combinedMean - combinedSigma * varianceGamma;
    const float3 varianceMaximum = combinedMean + combinedSigma * varianceGamma;
    const float3 clippedHistoryYCoCg = clipHistoryYCoCgToVarianceBox(historyYCoCg, varianceMinimum, varianceMaximum);

    const float clippingDistance = length(clippedHistoryYCoCg - historyYCoCg);
    const float clipRejectionBoost = saturate(clippingDistance * 2.5);
    const float minimumBlendWeight = frameUniforms.resolveTuningParameters.z;
    const float maximumBlendWeight = frameUniforms.resolveTuningParameters.w;
    const float warmupBlendFloor = 1.0 / float(max(frameUniforms.temporalFlagsAndCounters.w, 1u) + 1u);
    float currentSampleWeight =
        lerp(minimumBlendWeight, maximumBlendWeight, max(saturate(motionSpeedPixels * 0.08), clipRejectionBoost));
    currentSampleWeight = max(currentSampleWeight, warmupBlendFloor);
    currentSampleWeight = lerp(1.0, currentSampleWeight, depthConfidence);

    const float3 blendedYCoCg = lerp(clippedHistoryYCoCg, centerYCoCg, saturate(currentSampleWeight));
    const float3 resolvedLinearRadiance = expandLinearRadianceKaris(convertYCoCgToRgb(blendedYCoCg));
    resolvedHistoryColorOutputTexture.Store(pixelCoordinate, float4(resolvedLinearRadiance, 1.0));
}
