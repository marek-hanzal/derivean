#pragma once

#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <limits>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasSurfaceGap(const SurfaceVoxelColumn& column) noexcept {
    return column.ceilingLayer > column.floorLayer;
}

// Intersect occupied intervals on the near side with empty intervals on the far side.
// Swapping the arguments yields the opposite facing walls.
template <typename Append>
void forEachExposedSurfaceWall(const SurfaceVoxelColumn& inside, const SurfaceVoxelColumn& outside, Append append) {
    const auto expose = [&](std::int32_t lower, std::int32_t upper) {
        if (hasSurfaceGap(outside)) {
            const auto bottom = std::max(lower, outside.floorLayer);
            const auto top = std::min(upper, outside.ceilingLayer);
            if (top > bottom) {
                append(bottom, top);
            }
        }
        const auto bottom = std::max(lower, outside.topLayer);
        if (upper > bottom) {
            append(bottom, upper);
        }
    };
    constexpr auto below = std::numeric_limits<std::int32_t>::lowest();
    if (hasSurfaceGap(inside)) {
        expose(below, inside.floorLayer);
        expose(inside.ceilingLayer, inside.topLayer);
    } else {
        expose(below, inside.topLayer);
    }
}

} // namespace derivean::engine::surfaceExplorer
