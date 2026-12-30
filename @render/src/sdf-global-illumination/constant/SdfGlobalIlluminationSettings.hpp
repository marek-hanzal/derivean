#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::sdfGlobalIllumination {

inline constexpr std::uint32_t sdfGlobalIlluminationComputeThreadGroupSize = 8U;

inline constexpr std::uint32_t sdfGlobalIlluminationFlagTemporalActive = 1U;
inline constexpr std::uint32_t sdfGlobalIlluminationFlagResetHistory = 2U;
inline constexpr std::uint32_t sdfGlobalIlluminationFlagHasClipmapRadiance = 4U;
inline constexpr std::uint32_t sdfGlobalIlluminationFlagHasThermalEmission = 8U;

inline constexpr float sdfGlobalIlluminationBandAMaximumDistanceMeters = 142.0f;
inline constexpr float sdfGlobalIlluminationMaximumConeReachMeters = 26.0f;
inline constexpr float sdfGlobalIlluminationConeTangentHalfAperture = 0.55f;
inline constexpr float sdfGlobalIlluminationTemporalMinimumBlendWeight = 0.12f;

// Half-resolution 1280x720 @ 2560x1440:
// - 1x raw RGBA16F (7.03 MiB) + 2x history RGBA16F (14.06 MiB) + 2x packed guide R32_UINT (7.03 MiB) = 28.125 MiB.
inline constexpr std::size_t sdfGlobalIlluminationMaximumAllowedGpuBytesAt1440p = 32U * 1024U * 1024U;

[[nodiscard]] constexpr std::uint32_t computeSdfGlobalIlluminationGroupCount(std::uint32_t extentPixels) noexcept {
    return (extentPixels + sdfGlobalIlluminationComputeThreadGroupSize - 1U) /
           sdfGlobalIlluminationComputeThreadGroupSize;
}

} // namespace derivean::render::sdfGlobalIllumination
