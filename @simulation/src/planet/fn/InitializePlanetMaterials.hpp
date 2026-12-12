#pragma once

#include "planet/schema/PlanetMaterials.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::simulation::planet {

[[nodiscard]] std::shared_ptr<const PlanetMaterials> initializePlanetMaterials(const sphere::VoronoiSphereGrid& grid,
                                                                               std::uint64_t seed,
                                                                               double planetMassKilograms);

} // namespace derivean::simulation::planet
