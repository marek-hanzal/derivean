#pragma once

#include "pipeline/type/CompiledProductionSimulationPlan.hpp"


#include <string>

namespace derivean::simulation::pipeline {

std::string findProductionSimulationPlanDispatchBindingError(const CompiledProductionSimulationPlan& plan);

} // namespace derivean::simulation::pipeline
