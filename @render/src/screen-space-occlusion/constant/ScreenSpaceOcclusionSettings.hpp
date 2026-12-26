#pragma once

#include <cstdint>

namespace derivean::render::world {

// Half-resolution Jimenez et al. (2016) screen-space horizon-based ambient occlusion parameters (docs/credits.md).
inline constexpr std::uint32_t screenSpaceOcclusionComputeThreadGroupSize = 8U;
inline constexpr float screenSpaceOcclusionWorldRadiusMeters = 1.6f;
inline constexpr float screenSpaceOcclusionMinimumScreenRadiusPixels = 4.0f;
inline constexpr float screenSpaceOcclusionMaximumScreenRadiusPixels = 48.0f;
inline constexpr float screenSpaceOcclusionFadeStartMeters = 120.0f;
inline constexpr float screenSpaceOcclusionFadeEndMeters = 180.0f;

[[nodiscard]] constexpr std::uint32_t computeScreenSpaceOcclusionGroupCount(std::uint32_t pixelDimension) noexcept {
    return (pixelDimension + screenSpaceOcclusionComputeThreadGroupSize - 1U) /
           screenSpaceOcclusionComputeThreadGroupSize;
}

} // namespace derivean::render::world
