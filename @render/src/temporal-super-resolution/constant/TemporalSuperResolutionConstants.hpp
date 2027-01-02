#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::temporalSuperResolution {

// Dynamic resolution scale bounds and defaults (Halton 1960; Karis 2014; AMD FidelityFX RCAS 2021; docs/credits.md).
inline constexpr float minimumTemporalRenderScale = 0.60f;
inline constexpr float maximumTemporalRenderScale = 1.00f;
inline constexpr float defaultFixedTemporalRenderScale = 0.75f;
inline constexpr float retinaDefaultAutoSixtyRenderScale = 0.75f;
inline constexpr float retinaDefaultAutoOneHundredTwentyRenderScale = 0.75f;
inline constexpr float standardDefaultAutoOneHundredTwentyRenderScale = 0.85f;
inline constexpr std::uint32_t retinaDisplayWidthThresholdPixels = 2560U;
inline constexpr std::uint32_t retinaDisplayHeightThresholdPixels = 1440U;
inline constexpr std::uint32_t minimumInternalRenderDimensionPixels = 64U;

// Compute dispatch geometry and native-resolution HDR history format.
inline constexpr std::uint32_t temporalSuperResolutionComputeThreadGroupSize = 8U;
inline constexpr SDL_GPUTextureFormat temporalHistoryTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr SDL_GPUTextureFormat temporalMotionAndDepthTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t temporalHistoryBytesPerTexel = 8ULL;
inline constexpr std::size_t temporalMotionAndDepthBytesPerTexel = 8ULL;

// Halton (2, 3) phase cycle bounds scaling inversely with renderScale^2.
inline constexpr std::uint32_t minimumTemporalJitterPhaseCount = 8U;
inline constexpr std::uint32_t maximumTemporalJitterPhaseCount = 16U;

// Integrated AMD FidelityFX RCAS default sharpening strength and linear HDR upper clamp.
inline constexpr float defaultTemporalSharpeningStrength = 0.35f;
inline constexpr float temporalSuperResolutionMaximumLinearRadiance = 64000.0f;

// 10-frame sliding-window GPU frame-time governor with deadband and asymmetric hysteresis.
inline constexpr std::uint32_t temporalGovernorSlidingWindowSampleCount = 10U;
inline constexpr double targetSixtyFramesPerSecondMilliseconds = 1000.0 / 60.0;
inline constexpr double targetOneHundredTwentyFramesPerSecondMilliseconds = 1000.0 / 120.0;
inline constexpr double temporalGovernorOverBudgetThresholdRatio = 1.02;
inline constexpr double temporalGovernorHeadroomThresholdRatio = 0.80;
inline constexpr double temporalGovernorMinimumValidSampleMilliseconds = 0.05;
inline constexpr double temporalGovernorMaximumValidSampleMilliseconds = 100.0;
inline constexpr float temporalGovernorMaximumDecreaseStep = 0.05f;
inline constexpr float temporalGovernorMinimumDecreaseStep = 0.02f;
inline constexpr float temporalGovernorMaximumIncreaseStep = 0.025f;
inline constexpr float temporalGovernorMinimumIncreaseStep = 0.01f;
inline constexpr std::uint32_t temporalGovernorDecreaseCooldownFrames = 2U;
inline constexpr std::uint32_t temporalGovernorIncreaseCooldownFrames = 4U;
inline constexpr std::uint32_t temporalGovernorDirectionReversalHoldFrames = 6U;

// Camera-cut and teleport continuity thresholds for automatic temporal history invalidation.
inline constexpr float temporalHistoryCameraCutMaximumTranslationMeters = 250.0f;
inline constexpr float temporalHistoryCameraCutMinimumDirectionAlignment = 0.80f;
inline constexpr float temporalHistoryCameraCutMaximumAspectRatioDelta = 0.01f;

static_assert(minimumTemporalRenderScale >= 0.50f && minimumTemporalRenderScale < maximumTemporalRenderScale);
static_assert(defaultFixedTemporalRenderScale >= minimumTemporalRenderScale &&
              defaultFixedTemporalRenderScale <= maximumTemporalRenderScale);
static_assert(temporalGovernorHeadroomThresholdRatio < temporalGovernorOverBudgetThresholdRatio);
static_assert(temporalGovernorSlidingWindowSampleCount == 10U);

} // namespace derivean::render::temporalSuperResolution
