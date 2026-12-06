#pragma once

#include "pipeline/type/CompiledSimulationGraph.hpp"
#include "pipeline/type/SimulationPassSpecification.hpp"

#include <span>
#include <string_view>

namespace derivean::simulation::pipeline {

// Validates acyclicity, dependency ordering, equilibration dirty-field closure, and ablation rules.
CompiledSimulationGraph compileSimulationGraph(
    std::span<const SimulationPassSpecification> passSpecifications,
    std::span<const std::string_view> disabledProcessIdentifiers = {}
);

// Canonical verified pass DAGs shared by @simulation CPU reference and @render GPU Compute dispatch.
CompiledSimulationGraph buildCanonicalPlanetStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers = {}
);
CompiledSimulationGraph buildCanonicalRadiativeJumpGraph(
    std::span<const std::string_view> disabledProcessIdentifiers = {}
);
CompiledSimulationGraph buildCanonicalSurfaceStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers = {}
);

} // namespace derivean::simulation::pipeline
