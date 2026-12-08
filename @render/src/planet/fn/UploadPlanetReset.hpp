#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <span>

namespace derivean::render::simulation {

// Uploads initial cell, mantle, atmosphere, and atmospheric tracer states in one copy pass targeting
// inactive writable slots. Every required staging buffer is validated, mapped, copied, and unmapped
// before opening the copy pass, and destination cycling is disabled so any failure, cancellation,
// or post-execution null-fence rollback leaves every active GPU buffer untouched (#134, #385).
bool uploadPlanetResetStateWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetPlanetBufferIndex,
    std::uint32_t targetAtmosphereBufferIndex,
    std::uint32_t targetAtmosphereTracerBufferIndex,
    std::span<const engine::gpu::GpuPlanetCellState> planetCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> planetAtmosphereCellStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStates
) noexcept;

} // namespace derivean::render::simulation
