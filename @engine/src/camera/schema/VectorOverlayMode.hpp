#pragma once

#include <cstdint>

namespace derivean::engine::camera {

enum class VectorOverlayMode : std::uint8_t {
    None = 0,
    PlateVelocity = 1,
    SlabPull = 2,
    RidgePush = 3,
    MantleVelocity = 4,
};

} // namespace derivean::engine::camera
