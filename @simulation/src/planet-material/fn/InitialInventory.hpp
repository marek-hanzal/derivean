#pragma once

#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <cstdint>
#include <optional>
#include <span>

namespace derivean::simulation::planet {

[[nodiscard]] std::span<const world::MaterialDefinition> initialMaterialCatalog();
[[nodiscard]] std::optional<world::MaterialInventory> makeInitialInventory(std::shared_ptr<const world::WorldGrid> grid,
                                                                           std::optional<std::uint64_t> seed);

// Only the static initial profile is a valid continuation for this physics version.
[[nodiscard]] std::optional<HydrostaticProfile> validatedInitialProfile(const world::MaterialInventory& inventory);

} // namespace derivean::simulation::planet
