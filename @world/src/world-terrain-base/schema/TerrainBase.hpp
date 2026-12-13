#pragma once

#include "world-terrain-base/schema/TerrainPatch.hpp"

#include <cstdint>
#include <vector>

namespace derivean::world {

struct TerrainBase {
    std::uint32_t panelWidth{};
    double minimumHeightMeters{};
    double maximumHeightMeters{};
    std::vector<TerrainPatch> patches;
};

} // namespace derivean::world
