// Layer C Pass 2/3 Compute Shader: 2-pass separable Narrow-Range Bilateral Depth Filter (Truong & Yuksel, PACMCGIT /
// I3D 2018, doi:10.1145/3203201). Smooths 3D fluid particle depth into a continuous curved sheet with zero blobby
// sphere look while strictly rejecting foreground discontinuities and clamping background sheets at upperBound.
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Texture2D<float> inputLinearDepthTexture : register(t0, space0);
WTexture2D<float> outputLinearDepthTexture : register(u0, space1);
ConstantBuffer<UnifiedFluidNarrowRangeUniforms> filterUniforms : register(b0, space2);
#else
ConstantBuffer<UnifiedFluidNarrowRangeUniforms> filterUniforms;
Texture2D<float> inputLinearDepthTexture;
WTexture2D<float> outputLinearDepthTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint targetWidthPixels = filterUniforms.targetAndViewportDimensions.x;
    const uint targetHeightPixels = filterUniforms.targetAndViewportDimensions.y;
    if (threadIdentifier.x >= targetWidthPixels || threadIdentifier.y >= targetHeightPixels) {
        return;
    }

    const int2 centerCoordinate = int2(threadIdentifier.xy);
    const float centerDepthMeters = inputLinearDepthTexture.Load(int3(centerCoordinate, 0));
    if (centerDepthMeters <= 1.0e-4 || !isfinite(centerDepthMeters)) {
        outputLinearDepthTexture.Store(threadIdentifier.xy, 0.0);
        return;
    }

    const int filterRadiusPixels = clamp(int(round(filterUniforms.filterKernelParameters.x)), 1, 10);
    const float spatialSigmaPixels = max(filterUniforms.filterKernelParameters.y, 0.5);
    const float narrowRangeThresholdMeters = max(filterUniforms.filterKernelParameters.z, 0.05);
    const int2 stepDirection = int2(int(round(filterUniforms.filterDirectionAndTangentHalfFieldOfView.x)),
                                    int(round(filterUniforms.filterDirectionAndTangentHalfFieldOfView.y)));

    // Perspective-aware narrow range threshold scaled mildly by distance so distant waterfall sheets smooth cleanly.
    const float adaptiveThresholdMeters =
        narrowRangeThresholdMeters * clamp(1.0 + centerDepthMeters * 0.015, 1.0, 2.5);
    const float inverseTwoSpatialSigmaSquared = 0.5 / (spatialSigmaPixels * spatialSigmaPixels);
    const float inverseTwoRangeSigmaSquared = 0.5 / (adaptiveThresholdMeters * adaptiveThresholdMeters);

    float lowerBoundMeters = centerDepthMeters - adaptiveThresholdMeters;
    float upperBoundMeters = centerDepthMeters + adaptiveThresholdMeters;
    float weightedDepthSum = centerDepthMeters;
    float totalWeight = 1.0;

    [loop]
    for (int offset = 1; offset <= filterRadiusPixels; ++offset) {
        const float spatialWeight = exp(-float(offset * offset) * inverseTwoSpatialSigmaSquared);

        [unroll]
        for (int signIndex = 0; signIndex < 2; ++signIndex) {
            const int signedOffset = (signIndex == 0) ? offset : -offset;
            const int2 sampleCoordinate = clamp(centerCoordinate + stepDirection * signedOffset,
                                                int2(0, 0),
                                                int2(int(targetWidthPixels) - 1, int(targetHeightPixels) - 1));
            const float sampleDepthMeters = inputLinearDepthTexture.Load(int3(sampleCoordinate, 0));
            if (sampleDepthMeters <= 1.0e-4 || !isfinite(sampleDepthMeters)) {
                continue;
            }
            // Truong & Yuksel (2018) narrow-range gating:
            // - Strictly discard closer foreground jets below lowerBoundMeters (prevents foreground halo bleed).
            // - Clamp far background sheets to upperBoundMeters instead of pulling surface backward across void.
            if (sampleDepthMeters < lowerBoundMeters) {
                continue;
            }
            float clampedSampleDepthMeters = sampleDepthMeters;
            float rangeWeight = 1.0;
            if (sampleDepthMeters > upperBoundMeters) {
                clampedSampleDepthMeters = upperBoundMeters;
                rangeWeight = exp(-4.0 * adaptiveThresholdMeters * adaptiveThresholdMeters * inverseTwoRangeSigmaSquared);
            } else {
                const float differenceMeters = sampleDepthMeters - centerDepthMeters;
                rangeWeight = exp(-(differenceMeters * differenceMeters) * inverseTwoRangeSigmaSquared);
                // Narrow running upper bound toward closer smooth surface layers (Truong & Yuksel 2018 Sec. 4).
                upperBoundMeters = min(upperBoundMeters, sampleDepthMeters + adaptiveThresholdMeters);
            }
            const float combinedWeight = spatialWeight * rangeWeight;
            weightedDepthSum += clampedSampleDepthMeters * combinedWeight;
            totalWeight += combinedWeight;
        }
    }

    outputLinearDepthTexture.Store(threadIdentifier.xy, weightedDepthSum / max(totalWeight, 1.0e-5));
}
