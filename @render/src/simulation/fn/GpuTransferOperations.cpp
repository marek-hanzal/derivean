// Cohesive SDL_GPU buffer/transfer lifecycle and single-pass surface/ledger upload and download helpers (363 lines).
#include "simulation/fn/GpuTransferOperations.hpp"

#include <cstring>

namespace derivean::render::simulation {

namespace {

void releaseBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& bufferHandle) noexcept {
    if (bufferHandle != nullptr) {
        SDL_ReleaseGPUBuffer(device, bufferHandle);
        bufferHandle = nullptr;
    }
}

void releaseTransferIfValid(SDL_GPUDevice* device, SDL_GPUTransferBuffer*& transferHandle) noexcept {
    if (transferHandle != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferHandle);
        transferHandle = nullptr;
    }
}

void releasePipelineIfValid(SDL_GPUDevice* device, SDL_GPUComputePipeline*& pipelineHandle) noexcept {
    if (pipelineHandle != nullptr) {
        SDL_ReleaseGPUComputePipeline(device, pipelineHandle);
        pipelineHandle = nullptr;
    }
}

} // namespace

void releaseGpuSimulationResources(GpuSimulationResources& resources) noexcept {
    SDL_GPUDevice* device = resources.gpuDevice;
    if (device == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(device);
    for (std::size_t slot = 0U; slot < GpuSimulationResources::kProbeRingSlotCount; ++slot) {
        if (resources.probeFences[slot] != nullptr) {
            if (resources.probeFences[slot] != resources.pendingPlanetReadbackFence) {
                SDL_ReleaseGPUFence(device, resources.probeFences[slot]);
            }
            resources.probeFences[slot] = nullptr;
            resources.probeSequences[slot] = 0ULL;
        }
    }
    resources.lastDispatchedIncludedProbe = false;
    if (resources.pendingPlanetReadbackFence != nullptr) {
        SDL_ReleaseGPUFence(device, resources.pendingPlanetReadbackFence);
        resources.pendingPlanetReadbackFence = nullptr;
    }
    resources.lastDispatchedIncludedPlanetSnapshot = false;

    releasePipelineIfValid(device, resources.planetEdgeFluxPipeline);
    releasePipelineIfValid(device, resources.planetCellUpdatePipeline);
    releasePipelineIfValid(device, resources.planetRadiativeJumpPipeline);
    releasePipelineIfValid(device, resources.surfaceFluidStepPipeline);
    releasePipelineIfValid(device, resources.surfaceRadiativeJumpPipeline);
    releasePipelineIfValid(device, resources.surfaceFluidCouplePipeline);
    releasePipelineIfValid(device, resources.surfaceCouplingRefluxPipeline);
    releasePipelineIfValid(device, resources.surfaceFluidShiftPipeline);
    releasePipelineIfValid(device, resources.surfaceLedgerAccumulatePipeline);
    releasePipelineIfValid(device, resources.surfaceProbePipeline);

    releaseBufferIfValid(device, resources.materialTableBuffer);
    releaseBufferIfValid(device, resources.planetEdgeBuffer);
    releaseBufferIfValid(device, resources.planetTopologyBuffer);
    releaseBufferIfValid(device, resources.planetGlobeVertexBuffer);
    releaseBufferIfValid(device, resources.planetEdgeFluxBuffer);
    releaseBufferIfValid(device, resources.planetCellStateBuffers[0]);
    releaseBufferIfValid(device, resources.planetCellStateBuffers[1]);
    releaseBufferIfValid(device, resources.planetMantleLayerBuffers[0]);
    releaseBufferIfValid(device, resources.planetMantleLayerBuffers[1]);
    releaseBufferIfValid(device, resources.surfaceCellStateBuffers[0]);
    releaseBufferIfValid(device, resources.surfaceCellStateBuffers[1]);
    releaseBufferIfValid(device, resources.groupFluxScratchBuffer);
    releaseBufferIfValid(device, resources.domainBoundaryLedgerBuffer);
    releaseBufferIfValid(device, resources.probeOutputBuffer);
    releaseBufferIfValid(device, resources.surfacePlanetPatchBuffer);
    releaseBufferIfValid(device, resources.probeHorizonSeamPatchBuffer);

    releaseTransferIfValid(device, resources.planetUploadStagingBuffer);
    releaseTransferIfValid(device, resources.planetMantleLayerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.surfaceUploadStagingBuffer);
    releaseTransferIfValid(device, resources.ledgerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.surfacePlanetPatchUploadBuffer);
    releaseTransferIfValid(device, resources.probeHorizonSeamPatchUploadBuffer);
    resources.probeHorizonSeamTriangleCount = 0U;
    resources.cachedProbeSeamPlanetCellCount = 0U;
    resources.cachedProbeSeamAnchorUp = glm::vec3{0.0f, 0.0f, 0.0f};
    resources.cachedProbeSeamAnchorEast = glm::vec3{0.0f, 0.0f, 0.0f};
    for (SDL_GPUTransferBuffer*& probeBuffer : resources.probeDownloadBuffers) {
        releaseTransferIfValid(device, probeBuffer);
    }
    releaseTransferIfValid(device, resources.planetDownloadBuffer);
    releaseTransferIfValid(device, resources.planetMantleLayerDownloadBuffer);
    releaseTransferIfValid(device, resources.surfaceDownloadBuffer);
    releaseTransferIfValid(device, resources.ledgerDownloadBuffer);

    resources.gpuDevice = nullptr;
}

void uploadBufferWithinCommandBuffer(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount
) noexcept {
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, uploadStagingBuffer, true);
    if (mappedPointer == nullptr) {
        return;
    }
    std::memcpy(mappedPointer, sourceDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, uploadStagingBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUTransferBufferLocation transferSource{uploadStagingBuffer, 0U};
    SDL_GPUBufferRegion bufferDestination{destinationBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &transferSource, &bufferDestination, true);
    SDL_EndGPUCopyPass(copyPass);
}

bool uploadBufferBlocking(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount
) noexcept {
    if (gpuDevice == nullptr || destinationBuffer == nullptr || uploadStagingBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    uploadBufferWithinCommandBuffer(
        gpuDevice,
        commandBuffer,
        destinationBuffer,
        uploadStagingBuffer,
        sourceDataPointer,
        byteCount
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice, fence);
    }
    return true;
}

bool downloadBufferBlocking(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUBuffer* sourceBuffer,
    SDL_GPUTransferBuffer* downloadStagingBuffer,
    void* destinationDataPointer,
    std::uint32_t byteCount
) noexcept {
    if (gpuDevice == nullptr || sourceBuffer == nullptr || downloadStagingBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUBufferRegion sourceRegion{sourceBuffer, 0U, byteCount};
    SDL_GPUTransferBufferLocation destinationLocation{downloadStagingBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice, fence);
    } else {
        SDL_WaitForGPUIdle(gpuDevice);
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, downloadStagingBuffer, false);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(destinationDataPointer, mappedPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, downloadStagingBuffer);
    return true;
}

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
        resources.domainBoundaryLedgerBuffer,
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
        resources.domainBoundaryLedgerBuffer,
        resources.ledgerUploadStagingBuffer,
        ledger.data(),
        ledgerBytes
    );
}

bool downloadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates,
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
) {
    if (resources.gpuDevice == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceDownloadBuffer == nullptr ||
        resources.domainBoundaryLedgerBuffer == nullptr ||
        resources.ledgerDownloadBuffer == nullptr) {
        return false;
    }
    const std::uint32_t surfaceBytes =
        engine::gpu::gpuSurfaceTotalCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    outStates.resize(engine::gpu::gpuSurfaceTotalCellCount);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUBufferRegion surfaceSource{
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], 0U, surfaceBytes
    };
    SDL_GPUTransferBufferLocation surfaceDestination{resources.surfaceDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &surfaceSource, &surfaceDestination);

    SDL_GPUBufferRegion ledgerSource{resources.domainBoundaryLedgerBuffer, 0U, ledgerBytes};
    SDL_GPUTransferBufferLocation ledgerDestination{resources.ledgerDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &ledgerSource, &ledgerDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    } else {
        SDL_WaitForGPUIdle(resources.gpuDevice);
    }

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
    return true;
}

bool uploadActiveSurfaceAndLedger(
    const GpuSimulationResources& resources,
    std::span<const engine::gpu::GpuSurfaceCellState> states,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger,
    bool waitForCompletion
) noexcept {
    if (resources.gpuDevice == nullptr ||
        states.size() != engine::gpu::gpuSurfaceTotalCellCount ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceUploadStagingBuffer == nullptr ||
        resources.domainBoundaryLedgerBuffer == nullptr ||
        resources.ledgerUploadStagingBuffer == nullptr) {
        return false;
    }
    const std::uint32_t surfaceBytes =
        static_cast<std::uint32_t>(states.size() * sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));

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

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUTransferBufferLocation surfaceSource{resources.surfaceUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion surfaceDestination{
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], 0U, surfaceBytes
    };
    SDL_UploadToGPUBuffer(copyPass, &surfaceSource, &surfaceDestination, true);

    SDL_GPUTransferBufferLocation ledgerSource{resources.ledgerUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion ledgerDestination{resources.domainBoundaryLedgerBuffer, 0U, ledgerBytes};
    SDL_UploadToGPUBuffer(copyPass, &ledgerSource, &ledgerDestination, true);
    SDL_EndGPUCopyPass(copyPass);

    if (waitForCompletion) {
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
            SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        }
    } else {
        SDL_SubmitGPUCommandBuffer(commandBuffer);
    }
    return true;
}

} // namespace derivean::render::simulation
