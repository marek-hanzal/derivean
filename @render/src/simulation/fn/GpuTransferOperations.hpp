#pragma once

#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::simulation {

// Releases all GPU pipelines, buffers, transfer buffers, and pending fences cleanly.
void releaseGpuSimulationResources(GpuSimulationResources& resources) noexcept;

void uploadBufferWithinCommandBuffer(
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

// Downloads both the active surface buffer and domain boundary ledger in a single GPU copy pass and fence (#111).
bool downloadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates,
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
);

// Uploads both the active surface buffer and domain boundary ledger in a single GPU copy pass (#111).
// When waitForCompletion is false, GPU command-queue FIFO ordering guarantees completion before subsequent passes.
bool uploadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::span<const engine::gpu::GpuSurfaceCellState> states,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger,
    bool waitForCompletion = false
) noexcept;

} // namespace derivean::render::simulation
