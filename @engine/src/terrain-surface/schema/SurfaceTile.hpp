#pragma once
#include "terrain-surface/schema/SurfaceGeometry.hpp"
#include "voxel-grid/schema/VoxelBox.hpp"
#include "voxel-stream/schema/Source.hpp"
#include <memory>

namespace derivean::engine::terrainDetail {
// Display-only. Absence of a face carries no information about collision or occupancy.
struct SurfaceTile {
    voxelStream::Source source;
    voxelGrid::VoxelBox box;
    std::shared_ptr<const SurfaceGeometry> geometry;
    std::size_t faceCount = 0;
    // Charge a whole tile to each set. Across publications count the geometry payload
    // (storageBytes minus sizeof(SurfaceTile)) just once per distinct geometry.
    std::size_t storageBytes = 0;
    bool singlePlane = false;
};
} // namespace derivean::engine::terrainDetail
