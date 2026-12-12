#pragma once
#include "planet/schema/MaterialTransfer.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "planet/schema/StepProgress.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::planet {
[[nodiscard]] std::shared_ptr<const PlanetMaterials> applyMaterialTransfer(const PlanetMaterials& materials,
                                                                           const MaterialTransfer& transfer,
                                                                           time::SimulationClock target,
                                                                           const StepProgress* progress);
}
