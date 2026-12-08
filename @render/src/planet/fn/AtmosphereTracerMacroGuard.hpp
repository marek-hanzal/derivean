#pragma once

#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "pipeline/type/SimulationPlanToggleState.hpp"

#include <span>

namespace derivean::render::simulation {

// Returns true when any SCVT cell carries positive (or non-finite) airborne suspended tracer mass
// or a pending injection source payload that requires dynamic wind+tracer advection (#385).
bool hasActiveAirborneOrPendingAtmosphereTracer(
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> tracerCellStates
) noexcept;

// Enforces docs/world-authority.md: macro radiative jumps and orbital time-warp may not advance
// confirmed transport time over an active airborne or pending tracer payload when atmospheric
// dynamics and tracer transport are both enabled.
bool shouldBlockMacroRadiativeJumpForActiveAtmosphereTracer(
    const GpuSimulationResources& resources,
    const derivean::simulation::pipeline::SimulationPlanToggleState& toggleState
) noexcept;

// Updates resources.hasActiveAirborneOrPendingAtmosphereTracer conservatively from a completed
// GPU snapshot without overwriting an unsubmitted reset or racing an active recording frame.
void synchronizeActiveAtmosphereTracerFlagAfterReadback(
    GpuSimulationResources& resources,
    bool readbackHasActiveAirborneOrPendingTracer,
    bool isBlockingReadback
) noexcept;

} // namespace derivean::render::simulation
