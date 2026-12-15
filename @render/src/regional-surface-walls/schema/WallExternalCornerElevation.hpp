#pragma once

#include <cstdint>

namespace derivean::render::world {

struct WallExternalCornerElevation {
    std::uint64_t cornerOrderKey = 0U;
    float elevationMeters = 0.0f;
};

} // namespace derivean::render::world
