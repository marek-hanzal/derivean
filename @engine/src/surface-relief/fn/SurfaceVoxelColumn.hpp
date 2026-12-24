#pragma once

#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasSurfaceGap(const SurfaceVoxelColumn& column) noexcept {
    return column.ceilingLayer > column.floorLayer;
}

} // namespace derivean::engine::surfaceExplorer
