#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "voxel-grid/schema/VoxelBox.hpp"
#include <cstddef>

namespace derivean::engine::voxelGrid {
[[nodiscard]] bool validGeometryBox(VoxelBox box);
[[nodiscard]] VoxelBox haloBox(VoxelBox box);
[[nodiscard]] world::SpaceBox voxelSpaceBox(VoxelBox box);
[[nodiscard]] world::SpaceBox singleVoxelSpaceBox(VoxelIndex index);

// This layout is used only after the dimensions and coordinate range have been checked.
[[nodiscard]] inline std::size_t voxelCount(VoxelBox box) {
    return static_cast<std::size_t>((box.upper.coordinateX - box.lower.coordinateX) *
                                    (box.upper.coordinateY - box.lower.coordinateY) *
                                    (box.upper.coordinateZ - box.lower.coordinateZ));
}

[[nodiscard]] inline std::size_t voxelOffset(VoxelBox box, VoxelIndex index) {
    const auto width = box.upper.coordinateX - box.lower.coordinateX;
    const auto height = box.upper.coordinateY - box.lower.coordinateY;
    return static_cast<std::size_t>((index.coordinateZ - box.lower.coordinateZ) * width * height +
                                    (index.coordinateY - box.lower.coordinateY) * width +
                                    (index.coordinateX - box.lower.coordinateX));
}
} // namespace derivean::engine::voxelGrid
