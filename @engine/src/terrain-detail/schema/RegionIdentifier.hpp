#pragma once
#include "voxel-stream/schema/RegionCoordinate.hpp"

namespace derivean::engine::terrainDetail {
// The midpoint of the source box owns one cell of side 2 m * 2^level.
// Its support fits in twice that cell about the same centre, even across a planet axis.
struct RegionIdentifier {
    voxelStream::RegionCoordinate coordinate;
    unsigned level;

    auto operator<=>(const RegionIdentifier&) const = default;
};
} // namespace derivean::engine::terrainDetail
