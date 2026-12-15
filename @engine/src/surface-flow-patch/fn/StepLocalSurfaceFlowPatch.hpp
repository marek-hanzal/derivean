#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "time/schema/SimulationClock.hpp"

#include <expected>
#include <glm/vec3.hpp>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Returns true when the player has moved far enough from the patch anchor to warrant re-centering.
[[nodiscard]] bool shouldRecenterLocalSurfaceFlowPatch(const LocalSurfaceFlowPatch& patch,
                                                       glm::dvec3 currentDirectionUnit) noexcept;

// Advances the local 3D active patch by deltaSeconds using the exact same unified
// simulation::surfaceFlow::evolveSurfaceFlow solver and live astronomical Moon + Sun tidal forcing.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepLocalSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock, double deltaSeconds,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
