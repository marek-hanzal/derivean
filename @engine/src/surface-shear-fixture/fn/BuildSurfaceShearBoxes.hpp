#pragma once

#include "surface-shear-fixture/constant/SurfaceShearFixtureDimensions.hpp"
#include "surface-shear-fixture/schema/SurfaceShearPlacement.hpp"
#include "surface-voxel-box/fn/MakeSurfaceVoxelBox.hpp"

#include <array>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline std::array<SurfaceVoxelBox, 3> buildSurfaceShearBoxes(
    const SurfaceShearPlacement& placement, double groundElevationMeters) noexcept {
    const auto drivenCell = placement.initialDrivenCell;
    return {
        makeSurfaceVoxelBox(drivenCell + glm::ivec2{placement.carrierOffsetCells - shearCarrierCellCount / 2, 0},
            {shearCarrierCellCount, 1}, groundElevationMeters, 0, 1),
        makeSurfaceVoxelBox(drivenCell + glm::ivec2{placement.drivenOffsetCells, 0}, {1, 1}, groundElevationMeters, 1, 1),
        makeSurfaceVoxelBox(drivenCell + glm::ivec2{placement.followerOffsetCells, -1}, {1, 1}, groundElevationMeters, 1, 1),
    };
}

} // namespace derivean::engine::surfaceExplorer
