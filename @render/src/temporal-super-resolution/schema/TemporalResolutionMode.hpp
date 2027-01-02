#pragma once

#include <cstdint>

namespace derivean::render::temporalSuperResolution {

// Dynamic resolution and frame-time governor operating modes for Temporal Super-Resolution (TSR).
enum class TemporalResolutionMode : std::uint8_t {
    Native = 0U,
    FixedScale = 1U,
    Auto60FramesPerSecond = 2U,
    Auto120FramesPerSecond = 3U,
};

} // namespace derivean::render::temporalSuperResolution
