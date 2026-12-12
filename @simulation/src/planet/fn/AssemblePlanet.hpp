#pragma once

#include "planet/schema/PlanetAssembly.hpp"
#include "planet/schema/PlanetInterior.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetAssembly> assemblePlanet(PlanetInterior solution, std::uint32_t panelWidth);

} // namespace derivean::simulation::planet
