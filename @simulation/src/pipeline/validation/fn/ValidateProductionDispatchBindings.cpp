#include "pipeline/validation/fn/ValidateProductionDispatchBindings.hpp"


#include "pipeline/fn/CompileProductionSimulationPlan.hpp"

#include <algorithm>

namespace derivean::simulation::pipeline {

namespace {

// The identifiers are grouped by their owning dispatch switch, with radiogenic heating added separately.
constexpr std::uint64_t dispatchIdentifierRange(
    SimulationPassIdentifier first,
    SimulationPassIdentifier last
) noexcept {
    return (simulationPassIdentifierBit(last) << 1U) - simulationPassIdentifierBit(first);
}

constexpr std::uint64_t kPlanetStepDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::PlanetEdgeFlux, SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy
) | simulationPassIdentifierBit(SimulationPassIdentifier::PlanetRadiogenicHeating);
constexpr std::uint64_t kPlanetJumpDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::PlanetRadiativeJumpMantleLateralDiffusion,
    SimulationPassIdentifier::PlanetRadiativeJumpDifferentiationAndIsostasy
) | simulationPassIdentifierBit(SimulationPassIdentifier::PlanetRadiativeJumpRadiogenicHeating);
constexpr std::uint64_t kSurfaceJumpDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::SurfaceRadiativeCooling, SimulationPassIdentifier::SurfaceAnchorInteriorEquilibration
);
constexpr std::uint64_t kSurfaceStepDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::SurfaceContinuumStep, SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration
) | kSurfaceJumpDispatchBindings;

std::string findGraphDispatchBindingError(
    const CompiledSimulationGraph& graph,
    std::string_view graphName,
    std::span<const SimulationPassSpecification> productionSpecifications,
    std::uint64_t supportedDispatchBindings
) {
    if (!graph.isValid || graph.orderedPasses.size() != graph.activeDispatchFlags.size() ||
        graph.orderedPasses.size() != graph.enabledFlags.size()) {
        return std::string(graphName) + ": Invalid compiled graph.";
    }
    std::uint64_t declaredBindings = 0ULL;
    std::uint64_t enabledBindings = 0ULL;
    std::uint64_t activeBindings = 0ULL;
    for (std::size_t index = 0U; index < graph.orderedPasses.size(); ++index) {
        const auto& specification = graph.orderedPasses[index];
        const auto expected = std::find_if(
            productionSpecifications.begin(), productionSpecifications.end(),
            [&](const auto& canonical) { return canonical.identifier == specification.identifier; }
        );
        const std::uint64_t binding = simulationPassIdentifierBit(specification.passIdentifier);
        if ((binding & supportedDispatchBindings) == 0ULL || (binding & declaredBindings) != 0ULL ||
            expected == productionSpecifications.end() || specification != *expected) {
            return std::string(graphName) + ": No GPU dispatch binding for pass '" +
                std::string(specification.identifier) + "'.";
        }
        declaredBindings |= binding;
        if (graph.enabledFlags[index] != 0U) {
            enabledBindings |= binding;
        }
        if (graph.activeDispatchFlags[index] != 0U) {
            activeBindings |= binding;
        }
    }
    if (declaredBindings != supportedDispatchBindings || enabledBindings != graph.enabledPassIdentifierMask ||
        activeBindings != graph.activeDispatchPassIdentifierMask || (activeBindings & ~enabledBindings) != 0ULL) {
        return std::string(graphName) + ": Incomplete or inconsistent GPU dispatch bindings.";
    }
    return {};
}

} // namespace

std::string findProductionSimulationPlanDispatchBindingError(const CompiledProductionSimulationPlan& plan) {
    if (auto error = findGraphDispatchBindingError(
            plan.planetStepGraph, "PlanetStep", productionPlanetStepPassSpecifications(), kPlanetStepDispatchBindings
        ); !error.empty()) {
        return error;
    }
    if (auto error = findGraphDispatchBindingError(
            plan.planetRadiativeJumpGraph, "PlanetRadiativeJump", productionPlanetRadiativeJumpPassSpecifications(),
            kPlanetJumpDispatchBindings
        ); !error.empty()) {
        return error;
    }
    if (auto error = findGraphDispatchBindingError(
            plan.surfaceStepGraph, "SurfaceStep", productionSurfaceStepPassSpecifications(), kSurfaceStepDispatchBindings
        ); !error.empty()) {
        return error;
    }
    return findGraphDispatchBindingError(
        plan.surfaceRadiativeJumpGraph, "SurfaceRadiativeJump", productionSurfaceRadiativeJumpPassSpecifications(),
        kSurfaceJumpDispatchBindings
    );
}

} // namespace derivean::simulation::pipeline
