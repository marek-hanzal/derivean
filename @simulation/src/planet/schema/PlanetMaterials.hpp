#pragma once

#include "world-material/schema/MaterialInventory.hpp"

#include "thermal-contact/schema/ThermalContact.hpp"
#include <memory>
#include <vector>

namespace derivean::simulation::planet {

struct HydrostaticProfile;

struct PlanetMaterials {
    std::shared_ptr<const world::MaterialInventory> inventory;
    // Energy-only changes and a change of storage preserve mass and the grid.
    std::shared_ptr<const HydrostaticProfile> hydrostaticProfile{};
    std::shared_ptr<const std::vector<ThermalContact>> contacts{};
};

} // namespace derivean::simulation::planet
