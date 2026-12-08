#pragma once

#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/type/RadiativeJumpUniforms.hpp"
#include "time/type/SimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdint>

namespace derivean::render::simulation {

// Builds unified continuous phase-aware solar-insolation + radiative jump uniforms for planet and surface passes,
// deriving process activation flags strictly from the validated compiled execution plan when provided.
RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles
) noexcept;

} // namespace derivean::render::simulation
