#pragma once

#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/type/PlanetAtmosphereDynamicsUniforms.hpp"
#include "planet/type/PlanetConfiguration.hpp"

#include <cstdint>

namespace derivean::render::simulation {

// Packs 2-layer SCVT wind dynamics parameters into the b0 uniform buffer for PlanetAtmosphereEdgeFlux
// and PlanetAtmosphereCellUpdate (#384), preserving signed Coriolis angular velocity for +Omega / 0 / -Omega.
PlanetAtmosphereDynamicsUniforms buildPlanetAtmosphereDynamicsUniforms(
    std::uint32_t edgeCount,
    std::uint32_t cellCount,
    double substepDeltaSeconds,
    double signedCoriolisAngularVelocityRadiansPerSecond,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles
) noexcept;

} // namespace derivean::render::simulation
