// Pass 4 of Yusov (SIGGRAPH 2013) Epipolar Sampling God Rays: fullscreen depth-aware bilateral epipolar-to-screen
// unwarping and additive linear HDR composite into activeSceneColorTarget inside the active DRS viewport.
// Prevents radial aliasing across adjacent epipolar slices and enforces strict sky-vs-solid bilateral depth gating
// so bright sky shafts never bleed across dark foreground mountain silhouettes.
// Reference: Yusov, E. (2013), SIGGRAPH 2013 / Intel Corporation (docs/credits.md).
#include "epipolar-god-rays/EpipolarGodRaysShared.slang"
#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space3);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space3);
ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms : register(b2, space3);
Sampler2D<half4> epipolarInterpolatedScatteringTexture : register(t0, space2) : register(s0, space2);
Sampler2D epipolarDepthTexture : register(t1, space2) : register(s1, space2);
ByteAddressBuffer visibilityDepthBuffer : register(t2, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 3)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 3)]] ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms;
[[vk::binding(0, 2)]] Sampler2D<half4> epipolarInterpolatedScatteringTexture;
[[vk::binding(1, 2)]] Sampler2D epipolarDepthTexture;
[[vk::binding(2, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
#endif

uint loadCompositeEpipolarVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

float evaluateEpipolarBilateralDepthWeight(float pixelDepthMeters, bool pixelIsSky, float tapDepthMeters) {
    const bool tapIsSky = tapDepthMeters >= epipolarSkyDepthThresholdMeters;
    if (pixelIsSky != tapIsSky) {
        return 0.0;
    }
    if (pixelIsSky) {
        return 1.0;
    }
    const float relativeDepthDifference =
        abs(pixelDepthMeters - tapDepthMeters) / max(max(pixelDepthMeters, tapDepthMeters), 1.0);
    return exp(-relativeDepthDifference * 24.0);
}

[shader("fragment")]
half4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float compositeWeight = epipolarUniforms.sunHomogeneousAndWeight.w;
    if (compositeWeight <= 1.0e-5) {
        return half4(0.0h, 0.0h, 0.0h, 0.0h);
    }

    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const uint viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const uint viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const uint viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    if (pixelCoordinate.x < viewportOriginX || pixelCoordinate.y < viewportOriginY ||
        pixelCoordinate.x >= viewportOriginX + viewportWidthPixels ||
        pixelCoordinate.y >= viewportOriginY + viewportHeightPixels ||
        pixelCoordinate.x >= targetWidthPixels || pixelCoordinate.y >= targetHeightPixels) {
        return half4(0.0h, 0.0h, 0.0h, 0.0h);
    }

    const uint depthBits = loadCompositeEpipolarVisibilityDepthBits(pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x);
    float pixelLinearDepthMeters = epipolarSkyLinearDepthMeters;
    if (depthBits != 0u) {
        pixelLinearDepthMeters = convertVisibilityDepthToLinearMeters(
            asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w,
            cameraFrame.viewRightScaledAndFarPlaneMeters.w);
        if (!isfinite(pixelLinearDepthMeters) || pixelLinearDepthMeters <= 0.0) {
            pixelLinearDepthMeters = epipolarSkyLinearDepthMeters;
        }
    }
    const bool pixelIsSky = pixelLinearDepthMeters >= epipolarSkyDepthThresholdMeters;

    const float2 viewportCoordinate =
        (float2(pixelCoordinate) + float2(0.5, 0.5) - cameraFrame.viewportOriginAndInverseSize.xy) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 pixelNormalizedDevice =
        float2(viewportCoordinate.x * 2.0 - 1.0, 1.0 - viewportCoordinate.y * 2.0);

    float sliceCoordinate = 0.0;
    float sampleFraction = 0.0;
    projectScreenNormalizedDeviceToEpipolar(pixelNormalizedDevice, epipolarUniforms, sliceCoordinate, sampleFraction);

    const float sliceFloor = floor(sliceCoordinate);
    const float sliceFraction = saturate(sliceCoordinate - sliceFloor);
    uint sliceIndex0 = 0u;
    uint sliceIndex1 = 0u;
    if ((epipolarUniforms.featureFlagsAndReserved.x & epipolarFlagWrapSlices) != 0u) {
        sliceIndex0 = uint(int(sliceFloor) & int(epipolarSliceCount - 1u));
        sliceIndex1 = (sliceIndex0 + 1u) & (epipolarSliceCount - 1u);
    } else {
        sliceIndex0 = uint(clamp(int(sliceFloor), 0, int(epipolarSliceCount - 1u)));
        sliceIndex1 = uint(clamp(int(sliceFloor) + 1, 0, int(epipolarSliceCount - 1u)));
    }

    const float sampleScaled = saturate(sampleFraction) * float(epipolarMaximumSampleIndex);
    const uint sampleIndex0 = uint(min(floor(sampleScaled), float(epipolarMaximumSampleIndex)));
    const uint sampleIndex1 = min(sampleIndex0 + 1u, epipolarMaximumSampleIndex);
    const float sampleWeightFraction = saturate(sampleScaled - float(sampleIndex0));

    const float inverseSampleCount = 1.0 / float(epipolarSampleCount);
    const float inverseSliceCount = 1.0 / float(epipolarSliceCount);
    const float sampleCoordinate0 = (float(sampleIndex0) + 0.5) * inverseSampleCount;
    const float sampleCoordinate1 = (float(sampleIndex1) + 0.5) * inverseSampleCount;
    const float sliceCoordinate0 = (float(sliceIndex0) + 0.5) * inverseSliceCount;
    const float sliceCoordinate1 = (float(sliceIndex1) + 0.5) * inverseSliceCount;

    const float2 tapCoordinates[4] = {
        float2(sampleCoordinate0, sliceCoordinate0),
        float2(sampleCoordinate1, sliceCoordinate0),
        float2(sampleCoordinate0, sliceCoordinate1),
        float2(sampleCoordinate1, sliceCoordinate1),
    };
    const float bilinearWeights[4] = {
        (1.0 - sampleWeightFraction) * (1.0 - sliceFraction),
        sampleWeightFraction * (1.0 - sliceFraction),
        (1.0 - sampleWeightFraction) * sliceFraction,
        sampleWeightFraction * sliceFraction,
    };

    float3 weightedRadianceRgb = float3(0.0, 0.0, 0.0);
    float totalWeight = 0.0;
    float minimumSolidTapDepthMeters = epipolarSkyLinearDepthMeters;
    float3 nearestDepthTapRadianceRgb = float3(0.0, 0.0, 0.0);

    [unroll]
    for (int tapIndex = 0; tapIndex < 4; ++tapIndex) {
        const float2 tapCoordinate = tapCoordinates[tapIndex];
        const float tapDepthMeters = epipolarDepthTexture.SampleLevel(tapCoordinate, 0.0).r;
        const float3 tapRadianceRgb =
            float3(sanitizeHalfRadiance3(epipolarInterpolatedScatteringTexture.SampleLevel(tapCoordinate, 0.0).rgb));
        const float bilateralWeight =
            bilinearWeights[tapIndex] * evaluateEpipolarBilateralDepthWeight(pixelLinearDepthMeters, pixelIsSky, tapDepthMeters);
        weightedRadianceRgb += tapRadianceRgb * bilateralWeight;
        totalWeight += bilateralWeight;
        if (tapDepthMeters < minimumSolidTapDepthMeters) {
            minimumSolidTapDepthMeters = tapDepthMeters;
            nearestDepthTapRadianceRgb = tapRadianceRgb;
        }
    }

    float3 resolvedShaftRadianceRgb = float3(0.0, 0.0, 0.0);
    if (totalWeight > 1.0e-5) {
        resolvedShaftRadianceRgb = weightedRadianceRgb / totalWeight;
    } else if (!pixelIsSky && minimumSolidTapDepthMeters < epipolarSkyDepthThresholdMeters) {
        // Conservative depth-ratio attenuation if a thin silhouette pixel falls strictly between epipolar samples:
        // guarantees zero bright sky-shaft bleed onto dark foreground ridges.
        const float conservativeDepthScale =
            saturate(pixelLinearDepthMeters / max(minimumSolidTapDepthMeters, 1.0)) * 0.25;
        resolvedShaftRadianceRgb = nearestDepthTapRadianceRgb * conservativeDepthScale;
    }

    const float cameraExposure = surfaceUniforms.cameraExposureScale > 0.0 ? surfaceUniforms.cameraExposureScale : 0.94;
    const float displayScale = (surfaceUniforms.linearHdrOutput > 0.5) ? cameraExposure : (cameraExposure * 0.35);
    const float maximumOutputRadiance = (surfaceUniforms.linearHdrOutput > 0.5) ? maximumSafeHalfFloatRadiance : 1.0;
    const half3 finalAdditiveRadiance = clampLinearRadianceToSafeHalf3(
        resolvedShaftRadianceRgb * (compositeWeight * displayScale), maximumOutputRadiance);
    return half4(finalAdditiveRadiance, half(0.0h));
}
