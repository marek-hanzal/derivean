#pragma once

#include "horizon/type/SurfaceReliefEnvelope.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

// Computes the conservative global surface elevation envelope [m] (relative to planetRadiusMeters) shared by
// the planetary horizon crosshair probe and flight collision clearance checks (#120).
SurfaceReliefEnvelope computePlanetarySurfaceReliefEnvelope(const SimulationWorldState& worldState) noexcept;

} // namespace derivean::engine::world
