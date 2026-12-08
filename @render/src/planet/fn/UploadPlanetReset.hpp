#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <span>

namespace derivean::render::simulation {

// Uploads initial cell, mantle, and atmosphere states in one copy pass targeting an inactive planet slot.
// Every required staging buffer is validated, mapped, copied, and unmapped before opening the copy
// pass, and destination cycling is disabled so any staging/pass failure, command-buffer cancellation,
// or post-execution null-fence rollback leaves every active GPU buffer untouched (#134).
bool uploadPlanetResetStateWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetPlanetBufferIndex,
    std::uint32_t targetAtmosphereBufferIndex,
    std::span<const engine::gpu::GpuPlanetCellState> planetCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> planetAtmosphereCellStates
) noexcept;

} // namespace derivean::render::simulation
