#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"

#include <memory>

namespace derivean::world {
struct MaterialInventory;
}

namespace derivean::engine::surfaceExplorer {

// Keep the immutable terrain identity while all occupied voxel tops stay put.
// An invalid boundary cannot be projected as a flat planet.
[[nodiscard]] std::shared_ptr<const SurfaceRelief> prepareSurfaceRelief(
    const world::MaterialInventory& inventory, const std::shared_ptr<const SurfaceRelief>& previous = {});

} // namespace derivean::engine::surfaceExplorer
