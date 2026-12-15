#pragma once

#include <cstdint>

namespace derivean::render::world {

enum class SurfaceFlashlightMode : std::uint8_t {
    Off = 0U,
    Pocket = 1U,
    Searchlight = 2U,
    Flood = 3U,
};

} // namespace derivean::render::world
