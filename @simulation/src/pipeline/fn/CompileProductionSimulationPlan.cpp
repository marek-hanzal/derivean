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

CompiledSimulationGraph compileProductionSurfaceStepGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForSurface(toggleState, productionSurfaceStepPassSpecifications());
    return compileSimulationGraph(productionSurfaceStepPassSpecifications(), disabledProcesses);
}

CompiledSimulationGraph compileProductionSurfaceRadiativeJumpGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForSurface(toggleState, productionSurfaceRadiativeJumpPassSpecifications());
    return compileSimulationGraph(productionSurfaceRadiativeJumpPassSpecifications(), disabledProcesses);
}

CompiledProductionSimulationPlan compileProductionSimulationPlanFromSpecifications(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> planetStepSpecifications,
    std::span<const SimulationPassSpecification> planetRadiativeJumpSpecifications,
    std::span<const SimulationPassSpecification> surfaceStepSpecifications,
    std::span<const SimulationPassSpecification> surfaceRadiativeJumpSpecifications
) {
    CompiledProductionSimulationPlan plan{};
    plan.toggleState = toggleState;

    const std::vector<std::string_view> disabledPlanetStep =
        collectDisabledProcessesForPlanetStep(toggleState, planetStepSpecifications);
    const std::vector<std::string_view> disabledPlanetJump =
        collectDisabledProcessesForPlanetRadiativeJump(toggleState, planetRadiativeJumpSpecifications);
    const std::vector<std::string_view> disabledSurfaceStep =
        collectDisabledProcessesForSurface(toggleState, surfaceStepSpecifications);
    const std::vector<std::string_view> disabledSurfaceJump =
        collectDisabledProcessesForSurface(toggleState, surfaceRadiativeJumpSpecifications);

    plan.planetStepGraph = compileSimulationGraph(planetStepSpecifications, disabledPlanetStep);
    plan.planetRadiativeJumpGraph = compileSimulationGraph(planetRadiativeJumpSpecifications, disabledPlanetJump);
    plan.surfaceStepGraph = compileSimulationGraph(surfaceStepSpecifications, disabledSurfaceStep);
    plan.surfaceRadiativeJumpGraph = compileSimulationGraph(surfaceRadiativeJumpSpecifications, disabledSurfaceJump);

    if (!plan.planetStepGraph.isValid) {
        plan.errorMessage = "PlanetStep: " + plan.planetStepGraph.errorMessage;
        return plan;
    }
    if (!plan.planetRadiativeJumpGraph.isValid) {
        plan.errorMessage = "PlanetRadiativeJump: " + plan.planetRadiativeJumpGraph.errorMessage;
        return plan;
    }
    if (!plan.surfaceStepGraph.isValid) {
        plan.errorMessage = "SurfaceStep: " + plan.surfaceStepGraph.errorMessage;
        return plan;
    }
    if (!plan.surfaceRadiativeJumpGraph.isValid) {
        plan.errorMessage = "SurfaceRadiativeJump: " + plan.surfaceRadiativeJumpGraph.errorMessage;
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
        productionPlanetRadiativeJumpPassSpecifications(),
        productionSurfaceStepPassSpecifications(),
        productionSurfaceRadiativeJumpPassSpecifications()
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

CompiledSimulationGraph buildCanonicalSurfaceStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    return compileSimulationGraph(productionSurfaceStepPassSpecifications(), disabledProcessIdentifiers);
}

} // namespace derivean::simulation::pipeline
