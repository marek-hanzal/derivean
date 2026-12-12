#pragma once

#include "planet/schema/PlanetState.hpp"
#include "planet/schema/StepProgress.hpp"

#include "planet/schema/MaterialTransfer.hpp"
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetState> initializePlanet(PlanetConfiguration configuration = {});

// Each independent process sees the same confirmed state and target. The caller publishes
// the candidate together with the other results of this tick, or discards all of them.
[[nodiscard]] std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target,
                                                       StepProgress* progress = nullptr,
                                                       const MaterialTransfer* transfer = nullptr);

} // namespace derivean::simulation::planet
