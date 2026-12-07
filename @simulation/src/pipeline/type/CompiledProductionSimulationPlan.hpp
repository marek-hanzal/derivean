#pragma once

#include "pipeline/type/CompiledSimulationGraph.hpp"
#include "pipeline/type/SimulationPlanToggleState.hpp"

#include <string>

namespace derivean::simulation::pipeline {

// Validated set of compiled execution graphs driving production GPU simulation dispatch.
struct CompiledProductionSimulationPlan {
    bool isValid = false;
    std::string errorMessage;
    SimulationPlanToggleState toggleState{};
    CompiledSimulationGraph planetStepGraph{};
    CompiledSimulationGraph planetRadiativeJumpGraph{};
    CompiledSimulationGraph surfaceStepGraph{};
    CompiledSimulationGraph surfaceRadiativeJumpGraph{};
};

} // namespace derivean::simulation::pipeline
