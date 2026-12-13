#pragma once

#include "world-material/schema/MaterialInventory.hpp"

#include <span>

namespace derivean::simulation::planet {

[[nodiscard]] std::span<const world::MaterialDefinition> initialMaterialCatalog();
[[nodiscard]] std::optional<world::MaterialInventory> makeInitialInventory(
    std::shared_ptr<const world::WorldGrid> grid);

// Only the static initial profile is a valid continuation for this physics version.
[[nodiscard]] bool hasInitialInventory(const world::MaterialInventory& inventory);

} // namespace derivean::simulation::planet
