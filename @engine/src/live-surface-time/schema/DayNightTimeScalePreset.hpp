#pragma once

#include <cstdint>

namespace derivean::engine::liveSurfaceTime {

// Discrete player-selectable Day-Night time-scale presets for live 3D surface exploration.
// Scales astronomical and climatic progression independently from 1:1 real-time player physics.
enum class DayNightTimeScalePreset : std::uint8_t {
    Paused = 0U,
    RealTime = 1U,
    DefaultAccelerated = 2U,
    Fast = 3U,
    TimeLapse = 4U,
};

} // namespace derivean::engine::liveSurfaceTime
