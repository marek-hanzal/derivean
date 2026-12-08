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

// Submits a non-blocking single-copy-pass GPU->staging download of active surface cells, domain boundary
// ledger, and GPU anchor interior column, returning the completion fence (caller waits and releases, #111).
SDL_GPUFence* submitAsyncActiveSurfaceAndLedgerDownload(
    const GpuSimulationResources& resources
) noexcept;

// Downloads active surface cells, domain boundary ledger, and GPU anchor interior column in one copy pass + fence (#111, #112).
bool downloadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates,
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger,
    SurfaceAnchorInteriorColumn& outAnchorInteriorColumn
);

// Uploads active surface cells, domain boundary ledger, and GPU anchor interior column in one copy pass (#111, #112).
// When waitForCompletion is false, GPU command-queue FIFO ordering guarantees completion before subsequent passes.
bool uploadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::span<const engine::gpu::GpuSurfaceCellState> states,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    bool waitForCompletion = false
) noexcept;

} // namespace derivean::render::simulation
