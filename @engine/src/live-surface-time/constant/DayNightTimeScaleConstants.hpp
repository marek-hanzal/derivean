#pragma once

#include "live-surface-time/schema/DayNightTimeScaleDescriptor.hpp"
#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"

#include <array>
#include <cstddef>

namespace derivean::engine::liveSurfaceTime {

// Ordered Day-Night cycle presets: Pause (0x Photo Mode), 1x real-time, 30x default (1 solar day = 48 real minutes),
// 120x fast (12 real minutes/day), and 600x time-lapse (2.4 real minutes/day).
inline constexpr std::array<DayNightTimeScaleDescriptor, 5U> dayNightTimeScaleDescriptors{{
    {
        .preset = DayNightTimeScalePreset::Paused,
        .multiplier = 0U,
        .identifier = "paused",
        .shortLabel = "PAUSED",
        .buttonLabel = "Pause",
        .description = "Paused (Photo Mode)",
    },
    {
        .preset = DayNightTimeScalePreset::RealTime,
        .multiplier = 1U,
        .identifier = "1x",
        .shortLabel = "1×",
        .buttonLabel = "1×",
        .description = "Real-time (24 h/day)",
    },
    {
        .preset = DayNightTimeScalePreset::DefaultAccelerated,
        .multiplier = 30U,
        .identifier = "30x",
        .shortLabel = "30×",
        .buttonLabel = "30×",
        .description = "Default (48 min/day)",
    },
    {
        .preset = DayNightTimeScalePreset::Fast,
        .multiplier = 120U,
        .identifier = "120x",
        .shortLabel = "120×",
        .buttonLabel = "120×",
        .description = "Fast (12 min/day)",
    },
    {
        .preset = DayNightTimeScalePreset::TimeLapse,
        .multiplier = 600U,
        .identifier = "600x",
        .shortLabel = "600×",
        .buttonLabel = "600×",
        .description = "Time-Lapse (2.4 min/day)",
    },
}};

inline constexpr DayNightTimeScalePreset defaultDayNightTimeScalePreset = DayNightTimeScalePreset::DefaultAccelerated;
inline constexpr std::size_t dayNightTimeScalePresetCount = dayNightTimeScaleDescriptors.size();

} // namespace derivean::engine::liveSurfaceTime
