#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <array>
#include <span>
#include <vector>

namespace derivean::render::simulation {

bool downloadActiveSurfaceStates(
    const GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates
);

bool uploadActiveSurfaceStatesBlocking(
    const GpuSimulationResources& resources,
    std::span<const engine::gpu::GpuSurfaceCellState> states
) noexcept;

bool downloadSurfaceBoundaryLedger(
    const GpuSimulationResources& resources,
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
) noexcept;

bool uploadSurfaceBoundaryLedgerBlocking(
    const GpuSimulationResources& resources,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
) noexcept;

// Uploads the 32-byte GPU anchor interior column state onto an open command buffer (zero stalls).
// Returns false on any missing buffer, staging map failure, or copy pass error so callers can roll back (#111).
bool uploadSurfaceAnchorInteriorWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn
) noexcept;

} // namespace derivean::render::simulation
