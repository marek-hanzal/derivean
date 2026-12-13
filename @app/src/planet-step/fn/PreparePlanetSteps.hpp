#pragma once

#include "planet-step/schema/PlanetStepRequest.hpp"
#include "planet-step/schema/PlanetStepResult.hpp"
#include "planet/schema/StepProgress.hpp"

#include <vector>

namespace derivean::application {

[[nodiscard]] std::vector<PlanetStepResult> preparePlanetSteps(const PlanetStepRequest& request,
                                                               simulation::planet::StepProgress& progress);

} // namespace derivean::application
