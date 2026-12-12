#pragma once
#include "planet/schema/PlanetInterior.hpp"

namespace derivean::simulation::planet {
enum class Settlement { Converged, OutsideThermalDomain, Invalid };
[[nodiscard]] Settlement settleSilicates(PlanetInterior& solution, std::uint32_t panelWidth);
} // namespace derivean::simulation::planet
