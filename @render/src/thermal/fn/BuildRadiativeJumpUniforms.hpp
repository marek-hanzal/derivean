#pragma once

#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"
#include "time/type/SimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdint>

namespace derivean::render::simulation {

bool hasSurfaceThermalForcing(const derivean::simulation::planet::PlanetConfiguration& configuration) noexcept;

// Builds unified continuous phase-aware solar-insolation + radiative jump uniforms for planet and surface passes,
// deriving process activation flags strictly from the validated compiled execution plan when provided.
RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState = nullptr
) noexcept;

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState = nullptr
) noexcept;

} // namespace derivean::render::simulation
