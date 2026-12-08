#pragma once

#include "pipeline/type/CompiledProductionSimulationPlan.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/type/GpuSimulationResources.hpp"

namespace derivean::render::simulation {

// Ensures resources.executionPlan matches configuration toggles with zero heap allocation on cache hit.
// Recompiles and revalidates the production Pass DAG only at initialization or when toggles change.
bool synchronizeProductionSimulationPlan(
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& configuration
) noexcept;

// Installs the canonical production plan when the candidate matches its specifications and dispatch activation.
bool installValidatedProductionSimulationPlan(
    GpuSimulationResources& resources,
    const derivean::simulation::pipeline::CompiledProductionSimulationPlan& candidatePlan
) noexcept;

} // namespace derivean::render::simulation
