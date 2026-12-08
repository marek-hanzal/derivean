#pragma once

#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/type/PlanetAtmosphereTracerUniforms.hpp"
#include "planet/type/PlanetConfiguration.hpp"

namespace derivean::render::simulation {

// Packs PlanetAtmosphereTracerUniforms (b2, space2) from the authoritative PlanetConfiguration
// and validated compiled Pass DAG toggle state (#385).
PlanetAtmosphereTracerUniforms buildPlanetAtmosphereTracerUniforms(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles
) noexcept;

} // namespace derivean::render::simulation
