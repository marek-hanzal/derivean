#pragma once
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
};
} // namespace derivean::engine::terrainDetail
