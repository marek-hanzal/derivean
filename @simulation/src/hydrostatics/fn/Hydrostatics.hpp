#pragma once

#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "hydrostatics/schema/HydrostaticSample.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<HydrostaticProfile> deriveHydrostaticProfile(const world::MaterialInventory& inventory);
[[nodiscard]] std::optional<HydrostaticSample> sampleHydrostaticProfile(const HydrostaticProfile& profile,
                                                                        double radiusMeters);

} // namespace derivean::simulation::planet
