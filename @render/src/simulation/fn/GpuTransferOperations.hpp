#pragma once

#include "gpu/type/GpuSurfaceCellState.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::simulation {

// Releases all GPU pipelines, buffers, transfer buffers, and pending fences cleanly.
void releaseGpuSimulationResources(GpuSimulationResources& resources) noexcept;

bool uploadBufferWithinCommandBuffer(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount,
    bool cycleDestinationBuffer = true
) noexcept;

bool uploadBufferBlocking(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount
) noexcept;

bool downloadBufferBlocking(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUBuffer* sourceBuffer,
    SDL_GPUTransferBuffer* downloadStagingBuffer,
    void* destinationDataPointer,
    std::uint32_t byteCount
) noexcept;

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

// Atomically maps both downloaded planet cell and mantle layer transfer buffers before copying
// either payload into destination memory. If either buffer is missing or fails to map, neither
// destination buffer is modified and any mapped buffer is cleanly unmapped (#142).
bool copyDownloadedPlanetStateAndMantle(
    const GpuSimulationResources& resources,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept;

// Downloads planet and mantle buffers from the same slot in one copy pass + one fence (#111, #142).
// Uses private transfer buffers when an asynchronous publication owns the shared staging.
bool downloadPlanetStateAndMantleBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t planetBufferIndex,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept;

// Uploads the 32-byte GPU anchor interior column state onto an open command buffer (zero stalls).
// Returns false on any missing buffer, staging map failure, or copy pass error so callers can roll back (#111).
bool uploadSurfaceAnchorInteriorWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn
) noexcept;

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
