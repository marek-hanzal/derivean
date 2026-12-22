#pragma once

#include "planet/schema/SurfaceDayTimeJumpPreset.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::application {

inline constexpr std::array<SurfaceDayTimeJumpPreset, 7U> surfaceDayTimeJumpPresets{{
    {60, "1m"},
    {300, "5m"},
    {600, "10m"},
    {900, "15m"},
    {1800, "30m"},
    {3600, "1h"},
    {21600, "6h"},
}};

inline constexpr std::size_t defaultSurfaceDayTimeJumpPresetIndex = 3U;

[[nodiscard]] constexpr std::size_t clampSurfaceDayTimeJumpPresetIndex(std::size_t presetIndex) noexcept {
    return std::min(presetIndex, surfaceDayTimeJumpPresets.size() - 1U);
}

[[nodiscard]] constexpr std::size_t stepSurfaceDayTimeJumpPresetIndex(std::size_t currentIndex,
                                                                      int deltaSteps) noexcept {
    const auto clampedCurrent = static_cast<std::ptrdiff_t>(clampSurfaceDayTimeJumpPresetIndex(currentIndex));
    const auto maximumIndex = static_cast<std::ptrdiff_t>(surfaceDayTimeJumpPresets.size() - 1U);
    const auto stepped =
        std::clamp(clampedCurrent + static_cast<std::ptrdiff_t>(deltaSteps), std::ptrdiff_t{0}, maximumIndex);
    return static_cast<std::size_t>(stepped);
}

[[nodiscard]] constexpr SurfaceDayTimeJumpPreset surfaceDayTimeJumpPreset(std::size_t presetIndex) noexcept {
    return surfaceDayTimeJumpPresets[clampSurfaceDayTimeJumpPresetIndex(presetIndex)];
}

[[nodiscard]] constexpr std::int64_t surfaceDayTimeJumpSeconds(std::size_t presetIndex) noexcept {
    return surfaceDayTimeJumpPreset(presetIndex).durationSeconds;
}

[[nodiscard]] constexpr std::string_view surfaceDayTimeJumpLabel(std::size_t presetIndex) noexcept {
    return surfaceDayTimeJumpPreset(presetIndex).label;
}

} // namespace derivean::application
