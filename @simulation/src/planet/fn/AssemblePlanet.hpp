#pragma once

#include "planet/schema/PlanetAssembly.hpp"
#include "planet/schema/PlanetInterior.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetAssembly> assemblePlanet(PlanetInterior solution);

} // namespace derivean::simulation::planet
