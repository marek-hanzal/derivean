#pragma once

#include "surface-strip-fixture/constant/SurfaceStripFixtureDimensions.hpp"
#include "surface-strip-fixture/schema/SurfaceStripPlacement.hpp"
#include "surface-voxel-box/fn/MakeSurfaceVoxelBox.hpp"

#include <array>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline std::array<SurfaceVoxelBox, 3> buildSurfaceStripBoxes(
    SurfaceStripPlacement placement, double groundElevation) noexcept {
    const auto first = placement.firstStripCell;
    return {
        makeSurfaceVoxelBox(first - glm::ivec2{1, 0}, {1, 1}, groundElevation, 0, 2),
        makeSurfaceVoxelBox(first + glm::ivec2{-2, 1}, {2, 1}, groundElevation, 0, 2),
        makeSurfaceVoxelBox(first, {surfaceStripLengthCells, surfaceStripWidthCells}, groundElevation, placement.blockBaseLayer, 1),
    };
}

} // namespace derivean::engine::surfaceExplorer
