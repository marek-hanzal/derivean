#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::temporalAntialiasing {

// 16-phase Halton(2, 3) low-discrepancy sub-pixel jitter sequence (Halton 1960; Karis 2014; docs/credits.md).
inline constexpr std::uint32_t temporalAntialiasingHaltonPhaseCount = 16U;
inline constexpr std::uint32_t temporalAntialiasingComputeThreadGroupSize = 8U;

// Bitmask flags packed into TemporalAntialiasingFrameUniforms::temporalFlagsAndCounters.z.
inline constexpr std::uint32_t temporalDepthSourceVisibilityBufferBit = 1U << 0U;
inline constexpr std::uint32_t temporalDepthSourcePostOpaqueTextureBit = 1U << 1U;

// Strict VRAM ceiling at 2560x1440 (<= 40 MB binary and decimal: 37,785,600 bytes = 36.04 MiB = 37.79 MB).
inline constexpr std::size_t temporalAntialiasingMaximumAllowedGpuBytesAt1440p = 40ULL * 1000ULL * 1000ULL;

// Discontinuity detection thresholds separating smooth flight/chart re-anchoring from instant teleports/camera cuts.
inline constexpr double temporalAntialiasingTeleportResetDistanceMeters = 500.0;
inline constexpr double temporalAntialiasingMinimumContinuousLookDotProduct = 0.50;
inline constexpr double temporalAntialiasingProjectionParameterTolerance = 1.0e-4;

// Karis (2014) / Salvi (2016) variance clipping and adaptive feedback bounds.
inline constexpr float temporalAntialiasingVarianceGammaStatic = 1.25f;
inline constexpr float temporalAntialiasingVarianceGammaMoving = 0.80f;
inline constexpr float temporalAntialiasingMinimumCurrentSampleBlendWeight = 0.08f;
inline constexpr float temporalAntialiasingMaximumCurrentSampleBlendWeight = 0.24f;

// Gentle AMD FidelityFX RCAS sharpening applied strictly outside the temporal history feedback loop.
inline constexpr float temporalAntialiasingContrastAdaptiveSharpeningStrength = 0.55f;

static_assert(temporalAntialiasingHaltonPhaseCount == 16U);
static_assert(temporalAntialiasingComputeThreadGroupSize == 8U);
static_assert(temporalAntialiasingVarianceGammaStatic >= temporalAntialiasingVarianceGammaMoving);
static_assert(temporalAntialiasingMinimumCurrentSampleBlendWeight > 0.0f &&
              temporalAntialiasingMinimumCurrentSampleBlendWeight <
                  temporalAntialiasingMaximumCurrentSampleBlendWeight);

} // namespace derivean::render::temporalAntialiasing
