#pragma once

#include "planet/schema/PlanetState.hpp"
#include "planet/schema/StepProgress.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetState> initializePlanet(PlanetConfiguration configuration = {});

// The caller publishes the candidate together with the other results of this tick,
// or discards all of them. Unchanged inventories retain their snapshot identity.
[[nodiscard]] std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target,
                                                       StepProgress* progress = nullptr);

} // namespace derivean::simulation::planet
