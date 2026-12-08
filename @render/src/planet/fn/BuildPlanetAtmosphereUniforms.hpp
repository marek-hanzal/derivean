#pragma once

#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/type/PlanetAtmosphereUniforms.hpp"
#include "planet/type/PlanetConfiguration.hpp"

namespace derivean::render::simulation {

// Packs shared 2-layer dry atmosphere physical parameters into the b1 uniform buffer for both
// live continuum steps and deep-time radiative jumps.
PlanetAtmosphereUniforms buildPlanetAtmosphereUniforms(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles
) noexcept;

} // namespace derivean::render::simulation
