#pragma once

#include "planet/schema/PlanetMaterials.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <memory>

namespace derivean::simulation::planet {

struct PlanetAssembly {
    std::shared_ptr<const world::WorldGrid> grid;
    std::shared_ptr<const PlanetMaterials> materials;
};

} // namespace derivean::simulation::planet
