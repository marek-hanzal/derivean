#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "planet/schema/PlanetState.hpp"
#include "planet/schema/StepProgress.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] bool evolveHeat(const PlanetState& confirmed, PlanetState& candidate,
                              const astronomy::PlanetaryOrbitConfiguration& orbit, StepProgress* progress);

} // namespace derivean::simulation::planet
