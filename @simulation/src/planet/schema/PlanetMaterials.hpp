#pragma once

#include "world-material/schema/MaterialInventory.hpp"

#include <memory>

namespace derivean::simulation::planet {

struct HydrostaticProfile;

struct PlanetMaterials {
    std::shared_ptr<const world::MaterialInventory> inventory;
    // Derived once from this inventory. Static ticks and a change of storage share the same profile.
    std::shared_ptr<const HydrostaticProfile> hydrostaticProfile{};
};

} // namespace derivean::simulation::planet
