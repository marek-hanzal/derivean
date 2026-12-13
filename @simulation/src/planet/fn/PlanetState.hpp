#pragma once

#include "planet/schema/PlanetState.hpp"
#include "planet/schema/StepProgress.hpp"

#include <functional>
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetState> initializePlanet(PlanetConfiguration configuration = {});

// The caller publishes the candidate together with the other results of this tick,
// or discards all of them. Unchanged inventories retain their snapshot identity.
[[nodiscard]] std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target,
                                                       StepProgress* progress = nullptr);

// Only material evolution can run ahead of the preceding pulse. Resolve that
// exact predecessor before evaluating any adjacent-step physics or observations.
[[nodiscard]] bool sharesPlanetInterval(const PlanetState& source, time::SimulationClock target);
[[nodiscard]] std::optional<PlanetState> advancePlanetPulse(const PlanetState& source, time::SimulationClock target,
                                                            const std::function<const PlanetState*()>& predecessor);

} // namespace derivean::simulation::planet
