#include "filmic-post-process/FilmicPostProcessCommon.slang"

// Single-workgroup 256-bin percentile-trimmed luminance histogram resolver and asymmetric log-domain temporal
// eye-adaptation integrator (Lagarde & de Rousiers 2014, docs/credits.md). Clears luminanceHistogramBuffer
// in-place after reading so the next frame needs zero separate clear pass.
#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> luminanceHistogramBuffer : register(u0, space1);
RWStructuredBuffer<EyeAdaptationStateRecord> eyeAdaptationStateBuffer : register(u1, space1);
ConstantBuffer<EyeAdaptationResolveUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<EyeAdaptationResolveUniforms> uniforms;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> luminanceHistogramBuffer;
[[vk::binding(1, 1)]] RWStructuredBuffer<EyeAdaptationStateRecord> eyeAdaptationStateBuffer;
#endif

groupshared uint sharedBinCounts[256];
groupshared uint sharedPrefixCounts[256];
groupshared float sharedWeightedLogSum[256];
groupshared float sharedKeptSampleCount[256];

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint binIndex = groupThreadIdentifier.x;
    const uint binCount = luminanceHistogramBuffer[binIndex];
    // Reset histogram bin immediately for the subsequent frame.
    luminanceHistogramBuffer[binIndex] = 0u;

    sharedBinCounts[binIndex] = binCount;
    sharedPrefixCounts[binIndex] = binCount;
    GroupMemoryBarrierWithGroupSync();

    // Inclusive parallel prefix sum across all 256 histogram bins (8 steps).
    [unroll]
    for (uint stepOffset = 1u; stepOffset < 256u; stepOffset <<= 1u) {
        const uint leftPrefix = binIndex >= stepOffset ? sharedPrefixCounts[binIndex - stepOffset] : 0u;
        GroupMemoryBarrierWithGroupSync();
        sharedPrefixCounts[binIndex] += leftPrefix;
        GroupMemoryBarrierWithGroupSync();
    }

    const uint totalSampleCount = sharedPrefixCounts[255u];
    const float minimumLog2Luminance = uniforms.logLuminanceAndPercentiles.x;
    const float log2LuminanceSpan = uniforms.logLuminanceAndPercentiles.y;
    const float lowPercentile = clamp(uniforms.logLuminanceAndPercentiles.z, 0.0, 0.45);
    const float highPercentile = clamp(uniforms.logLuminanceAndPercentiles.w, lowPercentile + 0.05, 1.0);

    const float lowSampleThreshold = lowPercentile * float(totalSampleCount);
    const float highSampleThreshold = highPercentile * float(totalSampleCount);
    const float binIntervalEnd = float(sharedPrefixCounts[binIndex]);
    const float binIntervalStart = binIntervalEnd - float(sharedBinCounts[binIndex]);
    const float clippedEnd = clamp(binIntervalEnd, lowSampleThreshold, highSampleThreshold);
    const float clippedStart = clamp(binIntervalStart, lowSampleThreshold, highSampleThreshold);
    const float keptSamplesInBin = max(clippedEnd - clippedStart, 0.0);

    const float binLog2Luminance =
        minimumLog2Luminance + (float(binIndex) / float(filmicHistogramBinCount - 1u)) * log2LuminanceSpan;
    sharedWeightedLogSum[binIndex] = keptSamplesInBin * binLog2Luminance;
    sharedKeptSampleCount[binIndex] = keptSamplesInBin;
    GroupMemoryBarrierWithGroupSync();

    // Parallel reduction of kept weighted log2 luminance and kept sample count.
    [unroll]
    for (uint reductionStride = 128u; reductionStride > 0u; reductionStride >>= 1u) {
        if (binIndex < reductionStride) {
            sharedWeightedLogSum[binIndex] += sharedWeightedLogSum[binIndex + reductionStride];
            sharedKeptSampleCount[binIndex] += sharedKeptSampleCount[binIndex + reductionStride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (binIndex != 0u) {
        return;
    }

    const float minimumExposureScale = max(uniforms.exposureLimitsAndFlags.x, 1.0e-3);
    const float maximumExposureScale = max(uniforms.exposureLimitsAndFlags.y, minimumExposureScale);
    const float manualExposureScale = max(uniforms.exposureLimitsAndFlags.z, 1.0e-3);
    const uint packedFlags = uint(round(max(uniforms.exposureLimitsAndFlags.w, 0.0)));
    const bool autoExposureEnabled = (packedFlags & 1u) != 0u;
    const bool snapImmediately = (packedFlags & 2u) != 0u;

    const float totalKeptCount = sharedKeptSampleCount[0u];
    const float targetKeyLuminance = max(uniforms.adaptationTimingAndKey.w, 1.0e-3);
    const float filteredMeanLuminance =
        totalKeptCount > 0.5
            ? exp2(clamp(sharedWeightedLogSum[0u] / totalKeptCount, minimumLog2Luminance,
                         minimumLog2Luminance + log2LuminanceSpan))
            : targetKeyLuminance;
    const float rawTargetExposureScale =
        autoExposureEnabled ? (targetKeyLuminance / max(filteredMeanLuminance, 1.0e-4)) : manualExposureScale;
    const float targetExposureScale =
        autoExposureEnabled ? clamp(rawTargetExposureScale, minimumExposureScale, maximumExposureScale)
                            : manualExposureScale;

    const EyeAdaptationStateRecord previousState = eyeAdaptationStateBuffer[0u];
    const bool hasValidHistory =
        previousState.initializedFlag > 0.5 && isfinite(previousState.adaptedExposureScale) &&
        previousState.adaptedExposureScale > 1.0e-4;
    const float frameDeltaSeconds = uniforms.adaptationTimingAndKey.x;

    float adaptedExposureScale = targetExposureScale;
    if (!snapImmediately && hasValidHistory && frameDeltaSeconds > 0.0) {
        const float clampedPreviousExposure =
            clamp(previousState.adaptedExposureScale, minimumExposureScale, maximumExposureScale);
        // Dark-to-light glare recovery (target < previous) uses the fast time constant;
        // light-to-dark cave/night adaptation (target > previous) uses the slower physiological time constant.
        const float adaptationTimeConstantSeconds =
            targetExposureScale < clampedPreviousExposure ? max(uniforms.adaptationTimingAndKey.y, 1.0e-3)
                                                          : max(uniforms.adaptationTimingAndKey.z, 1.0e-3);
        const float adaptationBlend = 1.0 - exp(-frameDeltaSeconds / adaptationTimeConstantSeconds);
        adaptedExposureScale =
            exp2(lerp(log2(clampedPreviousExposure), log2(targetExposureScale), saturate(adaptationBlend)));
        adaptedExposureScale = clamp(adaptedExposureScale, minimumExposureScale, maximumExposureScale);
    }

    EyeAdaptationStateRecord nextState;
    nextState.adaptedExposureScale = isfinite(adaptedExposureScale) ? adaptedExposureScale : manualExposureScale;
    nextState.targetExposureScale = isfinite(targetExposureScale) ? targetExposureScale : manualExposureScale;
    nextState.filteredMeanLuminance = isfinite(filteredMeanLuminance) ? filteredMeanLuminance : targetKeyLuminance;
    nextState.initializedFlag = 1.0;
    eyeAdaptationStateBuffer[0u] = nextState;
}
