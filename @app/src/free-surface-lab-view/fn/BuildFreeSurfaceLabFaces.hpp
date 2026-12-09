#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <vector>

namespace derivean::application::freeSurfaceLab {

[[nodiscard]] std::vector<render::world::SurfaceVoxelFace> buildFreeSurfaceLabFaces(
    const simulation::freeSurfaceChannel::FreeSurfaceChannelState& state);

} // namespace derivean::application::freeSurfaceLab
