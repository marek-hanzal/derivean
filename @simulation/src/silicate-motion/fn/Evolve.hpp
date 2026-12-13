#pragma once
#include "planet/schema/PlanetMaterials.hpp"
#include "planet/schema/StepProgress.hpp"

namespace derivean::simulation::motion {
std::shared_ptr<const planet::PlanetMaterials> evolve(const planet::PlanetMaterials& source,
                                                      time::SimulationClock start, time::SimulationClock target,
                                                      planet::StepProgress* progress);
}
