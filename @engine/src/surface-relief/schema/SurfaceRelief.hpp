#pragma once

#include "regional-surface-relief/schema/RegionalSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <optional>


namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief {
    SurfaceVoxelColumn reference{};
    std::optional<RegionalSurfaceRelief> regions{};
};

} // namespace derivean::engine::surfaceExplorer
