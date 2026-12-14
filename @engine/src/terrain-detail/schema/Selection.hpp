#pragma once
#include "voxel-grid/schema/VoxelIndex.hpp"
#include "voxel-stream/schema/RegionCoordinate.hpp"
#include <cstddef>
#include <vector>

namespace derivean::engine::terrainDetail {
struct Selection {
    // Indices into the selected Coverage. Keep these available throughout a native transition.
    std::vector<std::size_t> visibleRegions;
    // Near work in priority order. An empty list requires no native window.
    std::vector<voxelStream::RegionCoordinate> nativeRegions;
    double focalLengthPixels = 0;
    // Ordered global lower corners of 32³ display tiles, including the native collision window.
    std::vector<voxelGrid::VoxelIndex> surfaceTiles{};
    bool surfaceTileBudgetExceeded = false;
};
} // namespace derivean::engine::terrainDetail
