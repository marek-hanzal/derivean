#pragma once
#include "world-contact/fn/Window.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-voxel/schema/VoxelIntersection.hpp"
#include <span>

namespace derivean::world {

// The voxel geometry remains in reference coordinates. Only the owner of the
// space swept between the reference and the displaced cut changes.
[[nodiscard]] ContactWindow materialWindow(const MaterialInventory& inventory, const MetricCube& cube,
                                           VolumeAddress root);
[[nodiscard]] std::optional<std::vector<VoxelPart>> materialParts(const MaterialInventory& inventory,
                                                                  const MetricCube& cube,
                                                                  std::span<const VoxelPart> reference);
} // namespace derivean::world
