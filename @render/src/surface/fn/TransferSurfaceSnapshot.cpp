#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include <cstring>

namespace derivean::render::simulation {

SDL_GPUFence* submitAsyncActiveSurfaceAndLedgerDownload(
    const GpuSimulationResources& resources
) noexcept {
    SDL_GPUBuffer* activeLedgerBuffer = activeDomainBoundaryLedgerBuffer(resources);
    SDL_GPUBuffer* activeAnchorInteriorBuffer = activeSurfaceAnchorInteriorBuffer(resources);
    if (resources.gpuDevice == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceDownloadBuffer == nullptr ||
        activeLedgerBuffer == nullptr ||
        resources.ledgerDownloadBuffer == nullptr ||
        activeAnchorInteriorBuffer == nullptr ||
        resources.surfaceAnchorInteriorDownloadBuffer == nullptr) {
        return nullptr;
    }
    const std::uint32_t surfaceBytes =
        engine::gpu::gpuSurfaceTotalCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    const std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return nullptr;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return nullptr;
    }
    SDL_GPUBufferRegion surfaceSource{
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], 0U, surfaceBytes
    };
    SDL_GPUTransferBufferLocation surfaceDestination{resources.surfaceDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &surfaceSource, &surfaceDestination);

    SDL_GPUBufferRegion ledgerSource{activeLedgerBuffer, 0U, ledgerBytes};
    SDL_GPUTransferBufferLocation ledgerDestination{resources.ledgerDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &ledgerSource, &ledgerDestination);

    SDL_GPUBufferRegion interiorSource{activeAnchorInteriorBuffer, 0U, anchorInteriorBytes};
    SDL_GPUTransferBufferLocation interiorDestination{resources.surfaceAnchorInteriorDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &interiorSource, &interiorDestination);
    SDL_EndGPUCopyPass(copyPass);

    return SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
}

bool downloadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates,
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger,
    SurfaceAnchorInteriorColumn& outAnchorInteriorColumn
) {
    SDL_GPUFence* downloadFence = submitAsyncActiveSurfaceAndLedgerDownload(resources);
    if (downloadFence == nullptr) {
        return false;
    }
    SDL_WaitForGPUFences(resources.gpuDevice, true, &downloadFence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, downloadFence);

    const std::uint32_t surfaceBytes =
        engine::gpu::gpuSurfaceTotalCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    const std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));
    outStates.resize(engine::gpu::gpuSurfaceTotalCellCount);

    void* mappedSurface = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer, false);
    if (mappedSurface == nullptr) {
        return false;
    }
    std::memcpy(outStates.data(), mappedSurface, surfaceBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer);

    void* mappedLedger = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.ledgerDownloadBuffer, false);
    if (mappedLedger == nullptr) {
        return false;
    }
    std::memcpy(outLedger.data(), mappedLedger, ledgerBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.ledgerDownloadBuffer);

    void* mappedInterior =
        SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorDownloadBuffer, false);
    if (mappedInterior == nullptr) {
        return false;
    }
    std::memcpy(&outAnchorInteriorColumn, mappedInterior, anchorInteriorBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorDownloadBuffer);
    return true;
}

bool uploadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::span<const engine::gpu::GpuSurfaceCellState> states,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    bool waitForCompletion
) noexcept {
    SDL_GPUBuffer* activeLedgerBuffer = activeDomainBoundaryLedgerBuffer(resources);
    SDL_GPUBuffer* activeAnchorInteriorBuffer = activeSurfaceAnchorInteriorBuffer(resources);
    if (resources.gpuDevice == nullptr ||
        states.size() != engine::gpu::gpuSurfaceTotalCellCount ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceUploadStagingBuffer == nullptr ||
        activeLedgerBuffer == nullptr ||
        resources.ledgerUploadStagingBuffer == nullptr ||
        activeAnchorInteriorBuffer == nullptr ||
        resources.surfaceAnchorInteriorUploadBuffer == nullptr) {
        return false;
    }
    const std::uint32_t surfaceBytes =
        static_cast<std::uint32_t>(states.size() * sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    const std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));

    void* mappedSurface = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceUploadStagingBuffer, true);
    if (mappedSurface == nullptr) {
        return false;
    }
    std::memcpy(mappedSurface, states.data(), surfaceBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceUploadStagingBuffer);

    void* mappedLedger = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.ledgerUploadStagingBuffer, true);
    if (mappedLedger == nullptr) {
        return false;
    }
    std::memcpy(mappedLedger, ledger.data(), ledgerBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.ledgerUploadStagingBuffer);

    void* mappedInterior =
        SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer, true);
    if (mappedInterior == nullptr) {
        return false;
    }
    std::memcpy(mappedInterior, &anchorInteriorColumn, anchorInteriorBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUTransferBufferLocation surfaceSource{resources.surfaceUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion surfaceDestination{
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], 0U, surfaceBytes
    };
    // Disable destination cycling so Path A never allocates an extra full-region pooled VRAM copy on D3D12 (#111).
    SDL_UploadToGPUBuffer(copyPass, &surfaceSource, &surfaceDestination, false);

    SDL_GPUTransferBufferLocation ledgerSource{resources.ledgerUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion ledgerDestination{activeLedgerBuffer, 0U, ledgerBytes};
    SDL_UploadToGPUBuffer(copyPass, &ledgerSource, &ledgerDestination, false);

    SDL_GPUTransferBufferLocation interiorSource{resources.surfaceAnchorInteriorUploadBuffer, 0U};
    SDL_GPUBufferRegion interiorDestination{activeAnchorInteriorBuffer, 0U, anchorInteriorBytes};
    SDL_UploadToGPUBuffer(copyPass, &interiorSource, &interiorDestination, false);
    SDL_EndGPUCopyPass(copyPass);

    if (waitForCompletion) {
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        return true;
    }
    return SDL_SubmitGPUCommandBuffer(commandBuffer);
}

} // namespace derivean::render::simulation
