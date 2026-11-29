#pragma once

#include "voxel/type/Grid.hpp"

namespace derivean {

// Horizontal bounds of changed natural terrain in the current tangent frame.
struct TerrainRegion {
    double minX{}, maxX{}, minZ{}, maxZ{};
};

inline bool overlaps(TerrainRegion region, Cell column, double size, double halo) {
    const double x = column.x * size, z = column.z * size;
    return x - halo <= region.maxX && x + size + halo >= region.minX &&
           z - halo <= region.maxZ && z + size + halo >= region.minZ;
}

} // namespace derivean
