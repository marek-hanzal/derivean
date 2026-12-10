#pragma once

#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <optional>

namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief {
    SurfaceVoxelColumn reference{};
    std::optional<PlanetarySurfaceRelief> planetaryCells{};
};

} // namespace derivean::engine::surfaceExplorer
