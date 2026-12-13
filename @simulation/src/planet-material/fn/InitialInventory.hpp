#pragma once

#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <cstdint>
#include <optional>
#include <span>

namespace derivean::simulation::planet {

struct ThermalHistory;

[[nodiscard]] std::span<const world::MaterialDefinition> initialMaterialCatalog();
[[nodiscard]] std::optional<world::MaterialInventory> makeInitialInventory(std::shared_ptr<const world::WorldGrid> grid,
                                                                           std::optional<std::uint64_t> seed);

// Validate the stored energy distribution without drawing the seed again.
[[nodiscard]] std::optional<HydrostaticProfile> validatedInitialProfile(const world::MaterialInventory& inventory);
[[nodiscard]] std::optional<HydrostaticProfile> validatedPlanetProfile(const world::MaterialInventory& inventory,
                                                                       time::SimulationClock clock,
                                                                       const ThermalHistory& history);

} // namespace derivean::simulation::planet
