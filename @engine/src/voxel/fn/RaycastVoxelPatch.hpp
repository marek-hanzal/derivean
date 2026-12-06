#pragma once

#include "voxel/type/LocalVoxelPatch.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/VoxelColumnSample.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::voxel {

// Intersects a camera ray in local ENU coordinates (X=East, Y=Up, Z=-North)
// against the quantized 0.125 m + 1/16 surface layer columns of LocalVoxelPatch.
VoxelColumnSample raycastLocalVoxelPatch(
    const LocalVoxelPatch& patch,
    const SurfaceAnchor& surfaceAnchor,
    const glm::vec3& rayOriginMeters,
    const glm::vec3& rayDirectionUnit,
    float maximumDistanceMeters
) noexcept;

} // namespace derivean::engine::voxel
