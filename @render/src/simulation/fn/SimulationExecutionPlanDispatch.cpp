#include "simulation/fn/SimulationExecutionPlanDispatch.hpp"

#include "pipeline/fn/CompileProductionSimulationPlan.hpp"

#include <cstdio>

namespace derivean::render::simulation {

namespace {

bool matchesCanonicalDispatch(
    const derivean::simulation::pipeline::CompiledSimulationGraph& candidate,
    const derivean::simulation::pipeline::CompiledSimulationGraph& canonical
) noexcept {
    return candidate.isValid &&
        candidate.orderedPasses == canonical.orderedPasses &&
        candidate.enabledFlags == canonical.enabledFlags &&
        candidate.activeDispatchFlags == canonical.activeDispatchFlags &&
        candidate.enabledPassIdentifierMask == canonical.enabledPassIdentifierMask &&
        candidate.activeDispatchPassIdentifierMask == canonical.activeDispatchPassIdentifierMask;
}

} // namespace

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
        std::fprintf(stderr, "[simulation] %s\n", compiledPlan.errorMessage.c_str());
        return false;
    }
    resources.executionPlan = std::move(compiledPlan);
    return true;
}

bool installValidatedProductionSimulationPlan(
    GpuSimulationResources& resources,
    const derivean::simulation::pipeline::CompiledProductionSimulationPlan& candidatePlan
) noexcept {
    if (!candidatePlan.isValid) {
        return false;
    }
    auto canonicalPlan = derivean::simulation::pipeline::compileProductionSimulationPlan(candidatePlan.toggleState);
    if (!canonicalPlan.isValid ||
        !matchesCanonicalDispatch(candidatePlan.planetStepGraph, canonicalPlan.planetStepGraph) ||
        !matchesCanonicalDispatch(candidatePlan.planetRadiativeJumpGraph, canonicalPlan.planetRadiativeJumpGraph) ||
        !matchesCanonicalDispatch(candidatePlan.surfaceStepGraph, canonicalPlan.surfaceStepGraph) ||
        !matchesCanonicalDispatch(candidatePlan.surfaceRadiativeJumpGraph, canonicalPlan.surfaceRadiativeJumpGraph)) {
        return false;
    }
    resources.executionPlan = std::move(canonicalPlan);
    return true;
}

} // namespace derivean::render::simulation
