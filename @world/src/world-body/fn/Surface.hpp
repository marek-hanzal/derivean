#pragma once
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::world {

// The physical interface moves between its two neighbouring grid cuts.
// The reference surfaces and all spatial addresses remain fixed.
[[nodiscard]] bool validSurfaceDisplacements(const MaterialInventory& inventory);
[[nodiscard]] int surfaceSide(const WorldGrid& grid, const VolumeAddress& root);
[[nodiscard]] double surfaceDisplacementMeters(const MaterialInventory& inventory, const VolumeAddress& root);
[[nodiscard]] double surfaceVolumeChangeCubicMeters(const MaterialInventory& inventory, const VolumeAddress& root);
[[nodiscard]] VolumeAddress displacedOwner(const MaterialInventory& inventory, VolumeAddress root, double radiusMeters);
} // namespace derivean::world
