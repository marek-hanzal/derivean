#pragma once

#include "gpu/type/GpuSurfaceCellState.hpp"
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
    std::uint32_t byteCount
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

// Downloads both active planet cell state and mantle layer state buffers in one copy pass + one fence (#111).
bool downloadPlanetStateAndMantleBlocking(
    const GpuSimulationResources& resources,
    void* outPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* outMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept;

// Uploads the 32-byte GPU anchor interior column state onto an open command buffer (zero stalls).
// Returns false on any missing buffer, staging map failure, or copy pass error so callers can roll back (#111).
bool uploadSurfaceAnchorInteriorWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn
) noexcept;

// Downloads only the 4 Domain 0 cells (256 bytes) surrounding physical origin (0, 0) from the active
// GPU surface buffer and evaluates the exact authoritative free-surface elevation and solid fraction
// matching SurfaceProbe.comp.slang (#112).
bool sampleAuthoritativeGpuOriginSurfaceFoot(
    const GpuSimulationResources& resources,
    double planetReferenceFluidDepthMeters,
    float& outFootHeightMeters,
    float& outFootSolidFraction
) noexcept;

} // namespace derivean::render::simulation
