#pragma once

#include "surface-drop-fixture/schema/SurfaceDropPlacement.hpp"
#include "surface-voxel-box/fn/MakeSurfaceVoxelBox.hpp"

#include <array>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline std::array<SurfaceVoxelBox, 2> buildSurfaceDropBoxes(
    SurfaceDropPlacement placement, double groundElevation) noexcept {
    const auto block = placement.fallingCell;
    return {
        makeSurfaceVoxelBox(block - glm::ivec2{1, 0}, {1, 1}, groundElevation, 0, 2),
        makeSurfaceVoxelBox(block, {1, 1}, groundElevation, placement.blockBaseLayer, 1),
    };
}

} // namespace derivean::engine::surfaceExplorer
