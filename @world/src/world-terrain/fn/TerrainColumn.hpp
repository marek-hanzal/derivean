#pragma once

#include "world-terrain/schema/TerrainColumn.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

struct Terrain;

// Caller supplies a unit direction on this terrain's sphere.
[[nodiscard]] TerrainColumn terrainColumn(const Terrain& terrain, Vector3Double direction) noexcept;

[[nodiscard]] inline bool hasTerrainGap(const TerrainColumn& column) noexcept {
    return column.ceilingHeightMeters > column.floorHeightMeters;
}

[[nodiscard]] inline bool terrainContains(const TerrainColumn& column, double heightMeters) noexcept {
    // The outward interval owns each exact cut, as in the spherical inventory.
    return heightMeters < column.surfaceHeightMeters &&
           (!hasTerrainGap(column) || heightMeters < column.floorHeightMeters ||
            heightMeters >= column.ceilingHeightMeters);
}

} // namespace derivean::world
