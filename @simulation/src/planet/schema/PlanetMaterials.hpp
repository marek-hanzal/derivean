#pragma once

#include "world-material/schema/MaterialInventory.hpp"

#include <memory>

namespace derivean::simulation::planet {

struct PlanetMaterials {
    std::shared_ptr<const world::MaterialInventory> inventory;
};

} // namespace derivean::simulation::planet
