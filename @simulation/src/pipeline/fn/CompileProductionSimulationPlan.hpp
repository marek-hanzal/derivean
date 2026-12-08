#pragma once

#include "pipeline/type/CompiledProductionSimulationPlan.hpp"
#include "pipeline/type/CompiledSimulationGraph.hpp"
#include "pipeline/type/SimulationPassSpecification.hpp"
#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/type/PlanetConfiguration.hpp"

#include <span>
#include <string_view>

namespace derivean::simulation::pipeline {

// Authoritative production pass specifications shared directly by @simulation validation and @render GPU dispatch.
std::span<const SimulationPassSpecification> productionPlanetStepPassSpecifications() noexcept;
std::span<const SimulationPassSpecification> productionPlanetRadiativeJumpPassSpecifications() noexcept;

// Extracts the compact toggle signature governing active processes from PlanetConfiguration.
SimulationPlanToggleState extractSimulationPlanToggleState(
    const planet::PlanetConfiguration& configuration
) noexcept;

// Compiles and validates individual production pass graphs for a given toggle state.
CompiledSimulationGraph compileProductionPlanetStepGraph(const SimulationPlanToggleState& toggleState);
CompiledSimulationGraph compileProductionPlanetRadiativeJumpGraph(const SimulationPlanToggleState& toggleState);
CompiledProductionSimulationPlan compileProductionSimulationPlanFromSpecifications(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> planetStepSpecifications,
    std::span<const SimulationPassSpecification> planetRadiativeJumpSpecifications
);

CompiledProductionSimulationPlan compileProductionSimulationPlan(const SimulationPlanToggleState& toggleState);
CompiledProductionSimulationPlan compileProductionSimulationPlan(const planet::PlanetConfiguration& configuration);

// Canonical verified pass DAGs with explicit ablation overrides for contract tests.
CompiledSimulationGraph buildCanonicalPlanetStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers = {}
);
CompiledSimulationGraph buildCanonicalRadiativeJumpGraph(
    std::span<const std::string_view> disabledProcessIdentifiers = {}
);
} // namespace derivean::simulation::pipeline
