#pragma once

#include "planet/schema/PlanetState.hpp"
#include "planet/schema/StepProgress.hpp"

#include "planet/schema/MaterialAction.hpp"
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetState> initializePlanet(PlanetConfiguration configuration = {});

// This changes only the calculation partition and can be evaluated at the same instant.
[[nodiscard]] std::shared_ptr<const PlanetMaterials> coarsenCalculation(const PlanetMaterials& materials,
                                                                        VolumeCoarsening site);

// Each independent process sees the same confirmed state and target. The caller publishes
// the candidate together with the other results of this tick, or discards all of them.
[[nodiscard]] std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target,
                                                       StepProgress* progress = nullptr,
                                                       const MaterialAction* action = nullptr);

} // namespace derivean::simulation::planet
