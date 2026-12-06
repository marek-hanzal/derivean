#pragma once

#include <cstdint>

namespace derivean::engine::camera {

enum class ViewMode : std::uint8_t {
    SurfaceVoxels = 0,
    OrbitalGlobe = 1,
};

} // namespace derivean::engine::camera
