#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdint>

namespace derivean::render::simulation {

// Waits (when waitForCompletion is true) or polls either a single ring slot (full-ring recycling in
// dispatchFrameSimulation) or all 4 probe ring slots (pollCompletedReadbacks). Both call sites share
// this exact generation-gated publishing rule and shared-fence cleanup so stale pre-reanchor probes
// can never overwrite a freshly translated collision map (#110 P1).
bool harvestCompletedProbeSlots(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion,
    std::uint32_t singleSlot = static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount)
) noexcept;

void applyAuthoritativeSurfaceResetGrounding(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState
) noexcept;

} // namespace derivean::render::simulation
