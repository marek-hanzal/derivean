#pragma once
#include <cstdint>

namespace derivean::engine::camera {
// Drawable pixels, measured from the top left after layout and display scaling.
struct FlightViewport {
    std::uint32_t leftPixels;
    std::uint32_t topPixels;
    std::uint32_t widthPixels;
    std::uint32_t heightPixels;

    bool operator==(const FlightViewport&) const = default;
};
} // namespace derivean::engine::camera
