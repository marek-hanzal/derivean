#pragma once

#include "world-lava/schema/LavaRelief.hpp"
#include "world-terrain-base/schema/TerrainBase.hpp"
#include "world-terrain/schema/TerrainRift.hpp"

#include <vector>

namespace derivean::world {

// Derived from a single committed inventory. Indices in each cell refer
// to whole profiles, including those crossing a panel or column boundary.
struct Terrain {
    double radiusMeters{};
    TerrainBase base;
    std::vector<TerrainRift> rifts;
    std::vector<std::uint32_t> offsets;
    std::vector<std::uint32_t> indices;
    double minimumHeightMeters{};
    double maximumHeightMeters{};
    LavaRelief lava{};
};

} // namespace derivean::world
