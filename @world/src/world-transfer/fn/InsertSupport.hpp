#pragma once

#include "world-material/schema/MaterialInventory.hpp"
#include "world-voxel/schema/VoxelPart.hpp"

namespace derivean::world {

// A carried interface is fixed in the insert frame. The containing root
// clips that interface at its current material boundaries.
[[nodiscard]] double insertVolumeCubicMeters(const MaterialInventory& inventory, const MetricCube& cube,
                                             const VoxelPart& root, const std::optional<CarriedCut>& cut, bool other);
[[nodiscard]] bool validInsertSupports(const MaterialInventory& inventory, const VolumeAddress& root,
                                       const MaterialLayout& layout);

} // namespace derivean::world
