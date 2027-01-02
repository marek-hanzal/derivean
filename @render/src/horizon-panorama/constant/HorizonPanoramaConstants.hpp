#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::horizonPanorama {

// 360-degree azimuth x elevation panoramic strip (2048 x 192: ~0.176 deg azimuth, ~0.050 deg horizon elevation; 4.5
// MiB).
inline constexpr std::uint32_t horizonPanoramaWidthTexels = 2048U;
inline constexpr std::uint32_t horizonPanoramaHeightTexels = 192U;
inline constexpr std::uint32_t horizonPanoramaSliceCount = 12U;
inline constexpr std::uint32_t horizonPanoramaSweepThreadGroupSize = 32U;
inline constexpr std::uint32_t horizonPanoramaShadeThreadGroupWidth = 8U;
inline constexpr std::uint32_t horizonPanoramaShadeThreadGroupHeight = 8U;
inline constexpr std::uint32_t horizonPanoramaAsyncReadbackSlotCount = 3U;

inline constexpr SDL_GPUTextureFormat horizonPanoramaRadianceTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr SDL_GPUTextureFormat horizonPanoramaDistanceTextureFormat = SDL_GPU_TEXTUREFORMAT_R32_FLOAT;

// Seamless 50-250 km far-field planetary horizon band with 45-55 km live-terrain handoff and 230-250 km sky dissolve.
inline constexpr float horizonPanoramaInnerMarchStartMeters = 44'000.0f;
inline constexpr float horizonPanoramaNearBlendStartMeters = 45'000.0f;
inline constexpr float horizonPanoramaNearBlendEndMeters = 55'000.0f;
inline constexpr float horizonPanoramaOuterFadeStartMeters = 230'000.0f;
inline constexpr float horizonPanoramaOuterMarchEndMeters = 250'000.0f;

// Symmetric elevation half-span (+-16 deg) around the observer's geometric horizon dip so the hyperbolic-sine warp
// anchors peak angular density (~0.050 deg/row) directly on the distant planetary horizon silhouette.
inline constexpr float horizonPanoramaHalfElevationSpanRadians = 0.28f;
inline constexpr float horizonPanoramaMinimumClampElevationRadians = -1.30899694f;
inline constexpr float horizonPanoramaMaximumClampElevationRadians = 0.78539816f;
inline constexpr float horizonPanoramaElevationWindowRebaseToleranceRadians = 0.03490659f;

// Observer and illumination invalidation thresholds for amortized 1/12-slice rolling updates vs synchronous warm-up.
inline constexpr float horizonPanoramaAmortizedHorizontalMoveMeters = 25.0f;
inline constexpr float horizonPanoramaAmortizedAltitudeChangeMeters = 8.0f;
inline constexpr float horizonPanoramaAmortizedSunDotThreshold = 0.9999965f;
inline constexpr float horizonPanoramaAmortizedMoonDotThreshold = 0.9999619f;
inline constexpr float horizonPanoramaFullRefreshHorizontalJumpMeters = 1'500.0f;
inline constexpr float horizonPanoramaFullRefreshAltitudeJumpMeters = 250.0f;
inline constexpr float horizonPanoramaFullRefreshSunDotThreshold = 0.9961947f;
inline constexpr float horizonPanoramaAtmospherePressureTolerance = 1.0e-4f;

// Outer ColumnContextClipmap ring bits (Rings 6, 7, 8 covering 24.6 km .. 1,048 km).
inline constexpr std::uint32_t horizonPanoramaClipmapOuterRingMask = (1U << 6U) | (1U << 7U) | (1U << 8U);

[[nodiscard]] constexpr std::uint32_t computeHorizonPanoramaSliceStartColumn(std::uint32_t sliceIndex) noexcept {
    return (sliceIndex * horizonPanoramaWidthTexels) / horizonPanoramaSliceCount;
}

[[nodiscard]] constexpr std::uint32_t computeHorizonPanoramaSliceEndColumn(std::uint32_t sliceIndex) noexcept {
    return ((sliceIndex + 1U) * horizonPanoramaWidthTexels) / horizonPanoramaSliceCount;
}

static_assert(horizonPanoramaWidthTexels % horizonPanoramaSweepThreadGroupSize == 0U);
static_assert(horizonPanoramaHeightTexels % horizonPanoramaShadeThreadGroupHeight == 0U);
static_assert(horizonPanoramaSliceCount > 0U && horizonPanoramaSliceCount <= 32U);
static_assert(horizonPanoramaInnerMarchStartMeters < horizonPanoramaNearBlendStartMeters);
static_assert(horizonPanoramaNearBlendStartMeters < horizonPanoramaNearBlendEndMeters);
static_assert(horizonPanoramaNearBlendEndMeters < horizonPanoramaOuterFadeStartMeters);
static_assert(horizonPanoramaOuterFadeStartMeters < horizonPanoramaOuterMarchEndMeters);

} // namespace derivean::render::horizonPanorama
