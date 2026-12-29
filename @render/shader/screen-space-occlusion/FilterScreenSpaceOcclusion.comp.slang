#include "screen-space-occlusion/ScreenSpaceOcclusionUniforms.slang"

// Shared-memory 5x5 depth-aware cross-bilateral spatial filter for half-resolution screen-space ambient occlusion.
// Preserves sharp rock cliff and boulder silhouettes while eliminating 2-slice interleaved gradient noise.
#ifdef DERIVEAN_DXIL
Sampler2D rawOcclusionAndDepthTexture : register(t0, space0) : register(s0, space0);
WTexture2D<float> filteredOcclusionOutput : register(u0, space1);
ConstantBuffer<ScreenSpaceOcclusionFilterUniforms> uniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
ConstantBuffer<ScreenSpaceOcclusionFilterUniforms> uniforms;
Sampler2D rawOcclusionAndDepthTexture;
WTexture2D<float> filteredOcclusionOutput;
#endif

groupshared float2 sharedOcclusionAndDepth[12][12];

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const int2 groupOrigin = int2(groupIdentifier.xy * 8u);
    const int2 maximumPixel = int2(uniforms.halfResolutionDimensions.xy) - int2(1, 1);
    const float2 inverseHalfSize = uniforms.inverseHalfSizeAndFadeEnd.xy;
    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    for (uint sampleIndex = localLinearIndex; sampleIndex < 144u; sampleIndex += 64u) {
        const uint tileRow = sampleIndex / 12u;
        const uint tileColumn = sampleIndex - tileRow * 12u;
        const int2 clampedPixel =
            clamp(groupOrigin + int2(int(tileColumn) - 2, int(tileRow) - 2), int2(0, 0), maximumPixel);
        const float2 textureCoordinate = (float2(clampedPixel) + float2(0.5, 0.5)) * inverseHalfSize;
        sharedOcclusionAndDepth[tileRow][tileColumn] =
            rawOcclusionAndDepthTexture.SampleLevel(textureCoordinate, 0.0).rg;
    }

    GroupMemoryBarrierWithGroupSync();

    if (threadIdentifier.x >= uniforms.halfResolutionDimensions.x ||
        threadIdentifier.y >= uniforms.halfResolutionDimensions.y) {
        return;
    }

    const uint centerRow = groupThreadIdentifier.y + 2u;
    const uint centerColumn = groupThreadIdentifier.x + 2u;
    const float2 centerSample = sharedOcclusionAndDepth[centerRow][centerColumn];
    const float centerDepthMeters = centerSample.g;
    if (centerDepthMeters <= 1.0e-5 || centerDepthMeters >= uniforms.inverseHalfSizeAndFadeEnd.z) {
        filteredOcclusionOutput.Store(threadIdentifier.xy, 1.0);
        return;
    }

    // Precomputed exp(-r^2 * 0.2743484) spatial weights indexed by squared integer offset r^2 in {0, 1, 2, 4, 5, 8},
    // eliminating 25 exp() evaluations per half-resolution pixel.
    static const float spatialGaussianWeightsBySquaredRadius[9] = {
        1.0000000, // r^2 = 0
        0.7600672, // r^2 = 1
        0.5777022, // r^2 = 2
        0.0000000, // unused
        0.3337398, // r^2 = 4
        0.2536647, // r^2 = 5
        0.0000000, // unused
        0.0000000, // unused
        0.1113823, // r^2 = 8
    };
    const float inverseDepthScale = 1.0 / max(0.08 * centerDepthMeters, 0.15);
    float weightedOcclusionSum = 0.0;
    float totalWeight = 0.0;
    [unroll]
    for (int offsetRow = -2; offsetRow <= 2; ++offsetRow) {
        [unroll]
        for (int offsetColumn = -2; offsetColumn <= 2; ++offsetColumn) {
            const float2 neighborSample =
                sharedOcclusionAndDepth[uint(int(centerRow) + offsetRow)][uint(int(centerColumn) + offsetColumn)];
            if (neighborSample.g <= 1.0e-5) {
                continue;
            }
            const int spatialRadiusSquared = offsetRow * offsetRow + offsetColumn * offsetColumn;
            const float spatialWeight = spatialGaussianWeightsBySquaredRadius[spatialRadiusSquared];
            const float relativeDepthDifference = abs(neighborSample.g - centerDepthMeters) * inverseDepthScale;
            // exp(-4.0 * d^2) == exp2(-4.0 * log2(e) * d^2) = exp2(-5.77078016 * d^2).
            const float depthWeight = exp2(-relativeDepthDifference * relativeDepthDifference * 5.77078016);
            const float combinedWeight = spatialWeight * depthWeight;
            weightedOcclusionSum += neighborSample.r * combinedWeight;
            totalWeight += combinedWeight;
        }
    }

    const float filteredOcclusion = totalWeight > 1.0e-5 ? saturate(weightedOcclusionSum / totalWeight) : centerSample.r;
    filteredOcclusionOutput.Store(threadIdentifier.xy, filteredOcclusion);
}
