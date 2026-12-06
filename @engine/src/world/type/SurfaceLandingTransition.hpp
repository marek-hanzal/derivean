#pragma once

#include "voxel/type/SurfaceAnchor.hpp"

namespace derivean::engine::world {

struct SurfaceLandingTransition {
    bool pendingRegionSwitch = false;
    voxel::SurfaceAnchor previousAnchor{};
    voxel::SurfaceAnchor targetAnchor{};
};

} // namespace derivean::engine::world
