#pragma once

#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <array>
#include <span>

namespace derivean::render::simulation {

// Atomically uploads initial planet cell states, planet mantle layer states, surface anchor
// interior column, and optional joint-reset surface boundary ledger + Delaunay spatial patch onto
// `commandBuffer` inside a single copy pass targeting inactive GPU buffer slots.
// Every required staging buffer is validated, mapped, copied, and unmapped before opening the copy
// pass, and destination cycling is disabled so any staging/pass failure, command-buffer cancellation,
// or post-execution null-fence rollback leaves every active GPU buffer untouched (#134).
bool uploadPlanetResetStateWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetPlanetBufferIndex,
    std::uint32_t targetAnchorInteriorBufferIndex,
    std::span<const engine::gpu::GpuPlanetCellState> planetCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    bool includeSurfaceResetPayloads = false,
    std::uint32_t targetBoundaryLedgerBufferIndex = 0U,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>* boundaryLedger = nullptr,
    const engine::gpu::SurfacePlanetSpatialPatch* surfacePlanetSpatialPatch = nullptr
) noexcept;

} // namespace derivean::render::simulation
