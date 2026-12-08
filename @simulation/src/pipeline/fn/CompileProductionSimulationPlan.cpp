#include "pipeline/fn/CompileProductionSimulationPlan.hpp"


#include "pipeline/fn/CompileSimulationGraph.hpp"
#include "pipeline/toggle/fn/CollectDisabledPasses.hpp"
#include "pipeline/validation/fn/ValidateProductionDispatchBindings.hpp"

#include <vector>

namespace derivean::simulation::pipeline {

CompiledSimulationGraph compileProductionPlanetStepGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForPlanetStep(toggleState, productionPlanetStepPassSpecifications());
    return compileSimulationGraph(productionPlanetStepPassSpecifications(), disabledProcesses);
}

CompiledSimulationGraph compileProductionPlanetRadiativeJumpGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForPlanetRadiativeJump(toggleState, productionPlanetRadiativeJumpPassSpecifications());
    return compileSimulationGraph(productionPlanetRadiativeJumpPassSpecifications(), disabledProcesses);
}

CompiledProductionSimulationPlan compileProductionSimulationPlanFromSpecifications(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> planetStepSpecifications,
    std::span<const SimulationPassSpecification> planetRadiativeJumpSpecifications
) {
    CompiledProductionSimulationPlan plan{};
    plan.toggleState = toggleState;

    const std::vector<std::string_view> disabledPlanetStep =
        collectDisabledProcessesForPlanetStep(toggleState, planetStepSpecifications);
    const std::vector<std::string_view> disabledPlanetJump =
        collectDisabledProcessesForPlanetRadiativeJump(toggleState, planetRadiativeJumpSpecifications);
    plan.planetStepGraph = compileSimulationGraph(planetStepSpecifications, disabledPlanetStep);
    plan.planetRadiativeJumpGraph = compileSimulationGraph(planetRadiativeJumpSpecifications, disabledPlanetJump);

    if (!plan.planetStepGraph.isValid) {
        plan.errorMessage = "PlanetStep: " + plan.planetStepGraph.errorMessage;
        return plan;
    }
    if (!plan.planetRadiativeJumpGraph.isValid) {
        plan.errorMessage = "PlanetRadiativeJump: " + plan.planetRadiativeJumpGraph.errorMessage;
        return plan;
    }
    plan.errorMessage = findProductionSimulationPlanDispatchBindingError(plan);
    plan.isValid = plan.errorMessage.empty();
    return plan;
}

CompiledProductionSimulationPlan compileProductionSimulationPlan(
    const SimulationPlanToggleState& toggleState
) {
    return compileProductionSimulationPlanFromSpecifications(
        toggleState,
        productionPlanetStepPassSpecifications(),
        productionPlanetRadiativeJumpPassSpecifications()
    );
}

CompiledProductionSimulationPlan compileProductionSimulationPlan(
    const planet::PlanetConfiguration& configuration
) {
    return compileProductionSimulationPlan(extractSimulationPlanToggleState(configuration));
}

CompiledSimulationGraph buildCanonicalPlanetStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    return compileSimulationGraph(productionPlanetStepPassSpecifications(), disabledProcessIdentifiers);
}

CompiledSimulationGraph buildCanonicalRadiativeJumpGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    return compileSimulationGraph(productionPlanetRadiativeJumpPassSpecifications(), disabledProcessIdentifiers);
}

} // namespace derivean::simulation::pipeline
