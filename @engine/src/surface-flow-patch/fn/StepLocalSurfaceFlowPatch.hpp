#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Computes the deterministic substep count and uniform substep duration for deltaSeconds.
void computeLocalSurfaceFlowSubstepSchedule(double deltaSeconds, int& substepCountOut,
                                            double& substepSecondsOut) noexcept;

// Advances the local 3D active patch by deltaSeconds using simulation::surfaceFlow::evolveSurfaceFlow
// under pure gravitational slopes, viscosity, radiation, layer K-2 conduction, and astronomical Moon + Sun
// degree-2 tidal forcing. Aggregates ALL substeps into the returned SurfaceFlowLedger and atomically retains
// the prior valid state if any substep or full-interval conservation check fails.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepLocalSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock, double deltaSeconds,
    simulation::surfaceFlow::SurfaceFlowWorkspace* externalWorkspace = nullptr, core::WorkQueue* workQueue = nullptr,
    simulation::surfaceFlow::SurfaceFlowState* rollbackStateBuffer = nullptr, std::uint64_t explicitPatchRevision = 0U,
    bool publishSnapshot = true, std::stop_token cancellation = {}, double astronomicalClockScale = 1.0);

} // namespace derivean::engine::surfaceFlowPatch
