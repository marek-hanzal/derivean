#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::filmicPostProcess {

// Canonical linear RGBA16F offscreen HDR scene format and filmic post-processing parameters:
// - 256-bin GPU luminance histogram and asymmetric eye adaptation (Lagarde & de Rousiers 2014)
// - 6-mip energy-conserving Dual-Kawase bloom with Karis firefly suppression (Jiménez 2014; Karis 2013)
// - Wide-angle optical veiling glare (Spencer et al. 1995; CIE 146:2002)
// - 32x32x32 log-inset AgX display lookup transform (Troy Sobotka 2022-2024)
// See docs/credits.md.
inline constexpr SDL_GPUTextureFormat hdrSceneTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t hdrSceneTextureBytesPerTexel = 8ULL;

inline constexpr std::size_t dualKawaseBloomMipCount = 6U;
inline constexpr std::size_t defaultVeilingGlareMipIndex = 4U;
inline constexpr std::uint32_t filmicComputeThreadGroupSize = 8U;
inline constexpr std::uint32_t luminanceHistogramThreadGroupSize = 16U;
inline constexpr std::uint32_t luminanceHistogramBinCount = 256U;
inline constexpr std::uint32_t agxDisplayLookupDimension = 32U;
inline constexpr std::uint32_t agxDisplayLookupThreadGroupSize = 8U;
inline constexpr std::uint32_t blueNoiseDitherDimension = 64U;
inline constexpr std::size_t blueNoiseDitherTextureBytesPerTexel = 4ULL;
inline constexpr std::uint32_t blueNoiseDitherFrameIndexMask = 4095U;

// 20 EV log2 luminance histogram span covering dark night caves (~0.001) through solar/magma peaks (1024.0).
inline constexpr float histogramMinimumLog2Luminance = -10.0f;
inline constexpr float histogramMaximumLog2Luminance = 10.0f;
inline constexpr float histogramLog2LuminanceSpan = histogramMaximumLog2Luminance - histogramMinimumLog2Luminance;

inline constexpr float defaultHistogramLowPercentile = 0.10f;
inline constexpr float defaultHistogramHighPercentile = 0.95f;
inline constexpr float defaultAutoExposureTargetKeyLuminance = 0.22f;
inline constexpr float defaultAutoExposureMinimumScale = 0.38f;
inline constexpr float defaultAutoExposureMaximumScale = 1.85f;
// Asymmetric physiological adaptation: rapid glare recovery (dark->light) vs slower dark adaptation (light->dark).
inline constexpr float defaultDarkToLightAdaptationTimeConstantSeconds = 0.45f;
inline constexpr float defaultLightToDarkAdaptationTimeConstantSeconds = 1.65f;

// Soft-knee threshold in exposed linear radiance units:
// Hard zero floor = threshold - softKnee = 0.90 -> strictly 0.0 glare on sunlit matte rock and snowpack,
// while incandescent molten rifts, solar optics, and extreme specular glints radiate smooth optical halos.
inline constexpr float defaultDualKawaseBloomThresholdRadiance = 1.15f;
inline constexpr float defaultDualKawaseBloomSoftKneeRadiance = 0.25f;
inline constexpr float defaultDualKawaseBloomIntensity = 0.28f;
inline constexpr float defaultPhysicalVeilingGlareIntensity = 0.08f;
inline constexpr float defaultDualKawaseUpsampleScatterWeight = 0.80f;
inline constexpr float defaultDualKawaseFilterRadiusTexels = 1.0f;

// Strictly below binary16 finite maximum (65,504.0) to prevent +Inf/NaN overflow during additive mip accumulation.
inline constexpr float maximumSafeHalfFloatRadiance = 64000.0f;
inline constexpr float maximumBloomMipRadiance = 16000.0f;

[[nodiscard]] constexpr float computeGeometricSeriesGain(float scatterWeight, std::size_t levelCount) noexcept {
    float sum = 0.0f;
    float weightPower = 1.0f;
    for (std::size_t level = 0U; level < levelCount; ++level) {
        sum += weightPower;
        weightPower *= scatterWeight;
    }
    return sum;
}

inline constexpr float defaultBloomPyramidNormalizationGain =
    computeGeometricSeriesGain(defaultDualKawaseUpsampleScatterWeight, dualKawaseBloomMipCount);
inline constexpr float defaultVeilingGlareNormalizationGain = computeGeometricSeriesGain(
    defaultDualKawaseUpsampleScatterWeight, dualKawaseBloomMipCount - defaultVeilingGlareMipIndex);

static_assert(hdrSceneTextureFormat == SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT);
static_assert(dualKawaseBloomMipCount == 6U);
static_assert(defaultVeilingGlareMipIndex < dualKawaseBloomMipCount);
static_assert(luminanceHistogramBinCount == 256U);
static_assert(agxDisplayLookupDimension == 32U);
static_assert(blueNoiseDitherDimension == 64U);
static_assert(blueNoiseDitherTextureBytesPerTexel == 4ULL);
static_assert(histogramLog2LuminanceSpan > 1.0f);
static_assert(defaultDualKawaseBloomThresholdRadiance > defaultDualKawaseBloomSoftKneeRadiance);
static_assert(defaultDualKawaseBloomSoftKneeRadiance > 0.0f);
static_assert(defaultDarkToLightAdaptationTimeConstantSeconds < defaultLightToDarkAdaptationTimeConstantSeconds);
static_assert(defaultDualKawaseBloomIntensity + defaultPhysicalVeilingGlareIntensity <= 0.90f);
static_assert(maximumSafeHalfFloatRadiance < 65504.0f);
static_assert(maximumBloomMipRadiance * defaultBloomPyramidNormalizationGain < 65504.0f);

} // namespace derivean::render::filmicPostProcess
