#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"

namespace derivean::render::simulation {

bool downloadActiveSurfaceStates(
    const GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates
) {
    const std::uint32_t surfaceBytes =
        engine::gpu::gpuSurfaceTotalCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    outStates.resize(engine::gpu::gpuSurfaceTotalCellCount);
    return downloadBufferBlocking(
        resources.gpuDevice,
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.surfaceDownloadBuffer,
        outStates.data(),
        surfaceBytes
    );
}

bool uploadActiveSurfaceStatesBlocking(
    const GpuSimulationResources& resources,
    std::span<const engine::gpu::GpuSurfaceCellState> states
) noexcept {
    if (states.size() != engine::gpu::gpuSurfaceTotalCellCount) {
        return false;
    }
    const std::uint32_t surfaceBytes =
        static_cast<std::uint32_t>(states.size() * sizeof(engine::gpu::GpuSurfaceCellState));
    return uploadBufferBlocking(
        resources.gpuDevice,
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.surfaceUploadStagingBuffer,
        states.data(),
        surfaceBytes
    );
}

bool downloadSurfaceBoundaryLedger(
    const GpuSimulationResources& resources,
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
) noexcept {
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    return downloadBufferBlocking(
        resources.gpuDevice,
        activeDomainBoundaryLedgerBuffer(resources),
        resources.ledgerDownloadBuffer,
        outLedger.data(),
        ledgerBytes
    );
}

bool uploadSurfaceBoundaryLedgerBlocking(
    const GpuSimulationResources& resources,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
) noexcept {
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    return uploadBufferBlocking(
        resources.gpuDevice,
        activeDomainBoundaryLedgerBuffer(resources),
        resources.ledgerUploadStagingBuffer,
        ledger.data(),
        ledgerBytes
    );
}

bool uploadSurfaceAnchorInteriorWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn
) noexcept {
    SDL_GPUBuffer* activeAnchorInteriorBuffer = activeSurfaceAnchorInteriorBuffer(resources);
    if (commandBuffer == nullptr || resources.gpuDevice == nullptr ||
        activeAnchorInteriorBuffer == nullptr ||
        resources.surfaceAnchorInteriorUploadBuffer == nullptr) {
        return false;
    }
    // Disable destination cycling so cancelling a transactional command buffer (Path C rollback)
    // never swaps out the departing anchor's backing GPU buffer handle (#111).
    return uploadBufferWithinCommandBuffer(
        resources.gpuDevice,
        commandBuffer,
        activeAnchorInteriorBuffer,
        resources.surfaceAnchorInteriorUploadBuffer,
        &anchorInteriorColumn,
        static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn)),
        false
    );
}

} // namespace derivean::render::simulation
