#pragma once

#include "voxel/type/Mesh.hpp"
#include "world/type/VoxelWorld.hpp"

namespace derivean {

FaceMesh meshTerrainChunk(const VoxelWorld& world, Cell key);

} // namespace derivean
