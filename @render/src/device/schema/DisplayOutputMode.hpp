#pragma once

#include <cstdint>

namespace derivean::render::device {

// Active display output transfer function and color gamut negotiated for the live swapchain.
enum class DisplayOutputMode : std::uint8_t {
    StandardDynamicRange = 0U,
    AppleExtendedDynamicRange = 1U,
    Hdr10PqRec2020 = 2U,
};

// User preference controlling whether native HDR swapchain output is negotiated automatically or forced to SDR.
enum class HighDynamicRangePreference : std::uint8_t {
    Automatic = 0U,
    ForceSdr = 1U,
};

} // namespace derivean::render::device
