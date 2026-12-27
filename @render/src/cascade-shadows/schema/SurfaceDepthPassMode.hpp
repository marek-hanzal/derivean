#pragma once

#include <cstdint>

namespace derivean::render::world {

// Selects depth-only rasterization convention shared across terrain, dynamic voxels, and volumetric bricks.
enum class SurfaceDepthPassMode : std::uint8_t {
    ShadowCascade,
    CameraDepthPrepass,
};

} // namespace derivean::render::world
