#include "simulation/fn/SimulationExecutionPlanDispatch.hpp"

#include "pipeline/fn/CompileProductionSimulationPlan.hpp"

namespace derivean::render::simulation {

bool synchronizeProductionSimulationPlan(
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& configuration
) noexcept {
    const derivean::simulation::pipeline::SimulationPlanToggleState requestedToggleState =
        derivean::simulation::pipeline::extractSimulationPlanToggleState(configuration);
    if (resources.executionPlan.isValid && resources.executionPlan.toggleState == requestedToggleState) {
        return true;
    }

    derivean::simulation::pipeline::CompiledProductionSimulationPlan compiledPlan =
        derivean::simulation::pipeline::compileProductionSimulationPlan(requestedToggleState);
    if (!compiledPlan.isValid) {
        return false;
    }
    resources.executionPlan = std::move(compiledPlan);
    return true;
}

bool installValidatedProductionSimulationPlan(
    GpuSimulationResources& resources,
    const derivean::simulation::pipeline::CompiledProductionSimulationPlan& candidatePlan
) noexcept {
    if (!candidatePlan.isValid ||
        !candidatePlan.planetStepGraph.isValid ||
        !candidatePlan.planetRadiativeJumpGraph.isValid ||
        !candidatePlan.surfaceStepGraph.isValid ||
        !candidatePlan.surfaceRadiativeJumpGraph.isValid) {
        return false;
    }
    resources.executionPlan = candidatePlan;
    return true;
}

} // namespace derivean::render::simulation
