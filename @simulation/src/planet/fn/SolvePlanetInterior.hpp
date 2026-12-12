#pragma once

#include "planet/schema/PlanetInterior.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetInterior> solvePlanetInterior(const formation::PreImpactState& preImpact);

} // namespace derivean::simulation::planet
