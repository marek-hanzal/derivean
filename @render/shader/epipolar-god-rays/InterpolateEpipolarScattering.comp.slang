// Pass 3 of Yusov (SIGGRAPH 2013) Epipolar Sampling God Rays: 1D depth-aware interpolation along each epipolar slice
// reconstructing full 512 x 256 scattering radiance from the sparse Pass 2 source samples without bleeding across
// mountain or canyon depth discontinuities.
// Reference: Yusov, E. (2013), SIGGRAPH 2013 / Intel Corporation (docs/credits.md).
#include "epipolar-god-rays/EpipolarGodRaysShared.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> epipolarInitialScatteringTexture : register(t0, space0) : register(s0, space0);
Sampler2D epipolarDepthTexture : register(t1, space0) : register(s1, space0);
Texture2D<uint> epipolarInterpolationSourceTexture : register(t2, space0);
WTexture2D<float4> epipolarInterpolatedScatteringTexture : register(u0, space1);
ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms;
[[vk::binding(0, 0)]] Sampler2D<half4> epipolarInitialScatteringTexture;
[[vk::binding(1, 0)]] Sampler2D epipolarDepthTexture;
[[vk::binding(2, 0)]] Texture2D<uint> epipolarInterpolationSourceTexture;
[[vk::binding(0, 1)]] WTexture2D<float4> epipolarInterpolatedScatteringTexture;
#endif

[numthreads(epipolarInterpolateThreadGroupSize, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint sampleIndex = threadIdentifier.x;
    const uint sliceIndex = threadIdentifier.y;
    if (sampleIndex >= epipolarSampleCount || sliceIndex >= epipolarSliceCount) {
        return;
    }

    const uint packedSources = epipolarInterpolationSourceTexture.Load(int3(int(sampleIndex), int(sliceIndex), 0));
    uint leftSourceIndex = 0u;
    uint rightSourceIndex = epipolarMaximumSampleIndex;
    unpackEpipolarInterpolationSources(packedSources, leftSourceIndex, rightSourceIndex);

    const float inverseSampleCount = 1.0 / float(epipolarSampleCount);
    const float sliceCoordinateV = (float(sliceIndex) + 0.5) * (1.0 / float(epipolarSliceCount));

    if (leftSourceIndex == sampleIndex && rightSourceIndex == sampleIndex) {
        const float2 directCoordinate = float2((float(sampleIndex) + 0.5) * inverseSampleCount, sliceCoordinateV);
        const half3 directRadiance =
            sanitizeHalfRadiance3(epipolarInitialScatteringTexture.SampleLevel(directCoordinate, 0.0).rgb);
        epipolarInterpolatedScatteringTexture.Store(uint2(sampleIndex, sliceIndex),
                                                    float4(float3(directRadiance), 1.0));
        return;
    }

    const float2 centerCoordinate = float2((float(sampleIndex) + 0.5) * inverseSampleCount, sliceCoordinateV);
    const float2 leftCoordinate = float2((float(leftSourceIndex) + 0.5) * inverseSampleCount, sliceCoordinateV);
    const float2 rightCoordinate = float2((float(rightSourceIndex) + 0.5) * inverseSampleCount, sliceCoordinateV);

    const half3 leftRadiance =
        sanitizeHalfRadiance3(epipolarInitialScatteringTexture.SampleLevel(leftCoordinate, 0.0).rgb);
    const half3 rightRadiance =
        sanitizeHalfRadiance3(epipolarInitialScatteringTexture.SampleLevel(rightCoordinate, 0.0).rgb);

    const float centerDepthMeters = epipolarDepthTexture.SampleLevel(centerCoordinate, 0.0).r;
    const float leftDepthMeters = epipolarDepthTexture.SampleLevel(leftCoordinate, 0.0).r;
    const float rightDepthMeters = epipolarDepthTexture.SampleLevel(rightCoordinate, 0.0).r;

    const float interpolationFraction =
        saturate(float(sampleIndex - leftSourceIndex) / float(max(rightSourceIndex - leftSourceIndex, 1u)));
    const bool centerIsSky = centerDepthMeters >= epipolarSkyDepthThresholdMeters;
    const bool leftIsSky = leftDepthMeters >= epipolarSkyDepthThresholdMeters;
    const bool rightIsSky = rightDepthMeters >= epipolarSkyDepthThresholdMeters;

    float leftDepthWeight = 0.0;
    if (centerIsSky == leftIsSky) {
        if (centerIsSky) {
            leftDepthWeight = 1.0;
        } else {
            const float relativeError =
                abs(centerDepthMeters - leftDepthMeters) / max(max(centerDepthMeters, leftDepthMeters), 1.0);
            leftDepthWeight = exp(-relativeError * 18.0);
        }
    }

    float rightDepthWeight = 0.0;
    if (centerIsSky == rightIsSky) {
        if (centerIsSky) {
            rightDepthWeight = 1.0;
        } else {
            const float relativeError =
                abs(centerDepthMeters - rightDepthMeters) / max(max(centerDepthMeters, rightDepthMeters), 1.0);
            rightDepthWeight = exp(-relativeError * 18.0);
        }
    }

    const float combinedLeftWeight = (1.0 - interpolationFraction) * leftDepthWeight;
    const float combinedRightWeight = interpolationFraction * rightDepthWeight;
    const float totalWeight = combinedLeftWeight + combinedRightWeight;

    float3 interpolatedRadiance = float3(0.0, 0.0, 0.0);
    if (totalWeight > 1.0e-5) {
        interpolatedRadiance =
            (float3(leftRadiance) * combinedLeftWeight + float3(rightRadiance) * combinedRightWeight) / totalWeight;
    } else if (leftDepthWeight >= rightDepthWeight && leftDepthWeight > 0.0) {
        interpolatedRadiance = float3(leftRadiance);
    } else if (rightDepthWeight > 0.0) {
        interpolatedRadiance = float3(rightRadiance);
    }

    // Touch epipolarUniforms to keep uniform buffer binding live on strict DXIL/SPIR-V validators.
    const float activityScale = epipolarUniforms.sunHomogeneousAndWeight.w > 0.0 ? 1.0 : 0.0;
    const half3 safeInterpolated = clampLinearRadianceToSafeHalf3(interpolatedRadiance * activityScale);
    epipolarInterpolatedScatteringTexture.Store(uint2(sampleIndex, sliceIndex),
                                                float4(float3(safeInterpolated), 1.0));
}
