#pragma once

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet/schema/PlanetMaterials.hpp"

#include <utility>

namespace derivean::simulation::planet {

// Construction and cold restoration derive the same reference. A change of
// backing store alone preserves the immutable inventory's physical content.
[[nodiscard]] inline std::shared_ptr<const PlanetMaterials> buildPlanetMaterials(world::MaterialInventory inventory) {
    auto profile = deriveHydrostaticProfile(inventory);
    if (!profile) {
        return {};
    }
    return std::make_shared<const PlanetMaterials>(
        std::make_shared<const world::MaterialInventory>(std::move(inventory)),
        std::make_shared<const HydrostaticProfile>(std::move(*profile)));
}

} // namespace derivean::simulation::planet
