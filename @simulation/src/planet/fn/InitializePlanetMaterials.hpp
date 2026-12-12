#pragma once

#include "planet/schema/PlanetInterior.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <memory>

namespace derivean::simulation::planet {

[[nodiscard]] std::shared_ptr<const PlanetMaterials> initializePlanetMaterials(const sphere::VoronoiSphereGrid& grid,
                                                                               PlanetInterior solution);

} // namespace derivean::simulation::planet
