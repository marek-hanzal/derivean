// Cohesive SDL_GPU buffer/transfer lifecycle and single-pass surface/ledger/interior upload and download helpers (519 lines).
#include "simulation/fn/GpuTransferOperations.hpp"

#include <algorithm>
#include <cmath>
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
    resources.snapCameraToNextOriginProbe = false;
    if (resources.pendingPlanetReadbackFence != nullptr) {
        SDL_ReleaseGPUFence(device, resources.pendingPlanetReadbackFence);
        resources.pendingPlanetReadbackFence = nullptr;
    }
    resources.lastDispatchedIncludedPlanetSnapshot = false;

    // Compute pipelines are owned by GraphicsDevice's pipeline cache.
    resources.planetEdgeFluxPipeline = nullptr;
    resources.planetCellUpdatePipeline = nullptr;
    resources.planetRadiativeJumpPipeline = nullptr;
    resources.surfaceFluidStepPipeline = nullptr;
    resources.surfaceInitializeDomainsPipeline = nullptr;
    resources.surfaceRadiativeJumpPipeline = nullptr;
    resources.surfaceAnchorInteriorStepPipeline = nullptr;
    resources.surfaceFluidCouplePipeline = nullptr;
    resources.surfaceCouplingRefluxPipeline = nullptr;
    resources.surfaceFluidShiftPipeline = nullptr;
    resources.surfaceLedgerAccumulatePipeline = nullptr;
    resources.surfaceProbePipeline = nullptr;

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
    releaseBufferIfValid(device, resources.surfaceAnchorInteriorBuffer);

    releaseTransferIfValid(device, resources.planetUploadStagingBuffer);
    releaseTransferIfValid(device, resources.planetMantleLayerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.surfaceUploadStagingBuffer);
    releaseTransferIfValid(device, resources.ledgerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.surfacePlanetPatchUploadBuffer);
    releaseTransferIfValid(device, resources.probeHorizonSeamPatchUploadBuffer);
    releaseTransferIfValid(device, resources.surfaceAnchorInteriorUploadBuffer);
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
    releaseTransferIfValid(device, resources.surfaceAnchorInteriorDownloadBuffer);

    resources.gpuDevice = nullptr;
}

bool uploadBufferWithinCommandBuffer(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount
) noexcept {
    if (gpuDevice == nullptr || commandBuffer == nullptr || destinationBuffer == nullptr ||
        uploadStagingBuffer == nullptr || sourceDataPointer == nullptr || byteCount == 0U) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, uploadStagingBuffer, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(mappedPointer, sourceDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, uploadStagingBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    SDL_GPUTransferBufferLocation transferSource{uploadStagingBuffer, 0U};
    SDL_GPUBufferRegion bufferDestination{destinationBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &transferSource, &bufferDestination, true);
    SDL_EndGPUCopyPass(copyPass);
    return true;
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
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!uploadBufferWithinCommandBuffer(
            gpuDevice,
            commandBuffer,
            destinationBuffer,
            uploadStagingBuffer,
            sourceDataPointer,
            byteCount
        )) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(gpuDevice, fence);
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
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger,
    SurfaceAnchorInteriorColumn& outAnchorInteriorColumn
) {
    if (resources.gpuDevice == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceDownloadBuffer == nullptr ||
        resources.domainBoundaryLedgerBuffer == nullptr ||
        resources.ledgerDownloadBuffer == nullptr ||
        resources.surfaceAnchorInteriorBuffer == nullptr ||
        resources.surfaceAnchorInteriorDownloadBuffer == nullptr) {
        return false;
    }
    const std::uint32_t surfaceBytes =
        engine::gpu::gpuSurfaceTotalCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    const std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));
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

    SDL_GPUBufferRegion interiorSource{resources.surfaceAnchorInteriorBuffer, 0U, anchorInteriorBytes};
    SDL_GPUTransferBufferLocation interiorDestination{resources.surfaceAnchorInteriorDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &interiorSource, &interiorDestination);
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
    if (resources.gpuDevice == nullptr ||
        states.size() != engine::gpu::gpuSurfaceTotalCellCount ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceUploadStagingBuffer == nullptr ||
        resources.domainBoundaryLedgerBuffer == nullptr ||
        resources.ledgerUploadStagingBuffer == nullptr ||
        resources.surfaceAnchorInteriorBuffer == nullptr ||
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
    SDL_UploadToGPUBuffer(copyPass, &surfaceSource, &surfaceDestination, true);

    SDL_GPUTransferBufferLocation ledgerSource{resources.ledgerUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion ledgerDestination{resources.domainBoundaryLedgerBuffer, 0U, ledgerBytes};
    SDL_UploadToGPUBuffer(copyPass, &ledgerSource, &ledgerDestination, true);

    SDL_GPUTransferBufferLocation interiorSource{resources.surfaceAnchorInteriorUploadBuffer, 0U};
    SDL_GPUBufferRegion interiorDestination{resources.surfaceAnchorInteriorBuffer, 0U, anchorInteriorBytes};
    SDL_UploadToGPUBuffer(copyPass, &interiorSource, &interiorDestination, true);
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

bool downloadPlanetStateAndMantleBlocking(
    const GpuSimulationResources& resources,
    void* outPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* outMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept {
    if (resources.gpuDevice == nullptr ||
        outPlanetCellData == nullptr || outMantleLayerData == nullptr ||
        planetCellByteCount == 0U || mantleLayerByteCount == 0U ||
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex] == nullptr ||
        resources.planetDownloadBuffer == nullptr ||
        resources.planetMantleLayerDownloadBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUBufferRegion planetSource{
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex], 0U, planetCellByteCount
    };
    SDL_GPUTransferBufferLocation planetDestination{resources.planetDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &planetSource, &planetDestination);

    SDL_GPUBufferRegion mantleSource{
        resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex], 0U, mantleLayerByteCount
    };
    SDL_GPUTransferBufferLocation mantleDestination{resources.planetMantleLayerDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &mantleSource, &mantleDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);

    void* mappedPlanet = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.planetDownloadBuffer, false);
    if (mappedPlanet == nullptr) {
        return false;
    }
    std::memcpy(outPlanetCellData, mappedPlanet, planetCellByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetDownloadBuffer);

    void* mappedMantle = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.planetMantleLayerDownloadBuffer, false);
    if (mappedMantle == nullptr) {
        return false;
    }
    std::memcpy(outMantleLayerData, mappedMantle, mantleLayerByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetMantleLayerDownloadBuffer);
    return true;
}

bool uploadSurfaceAnchorInteriorWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn
) noexcept {
    if (commandBuffer == nullptr || resources.gpuDevice == nullptr ||
        resources.surfaceAnchorInteriorBuffer == nullptr ||
        resources.surfaceAnchorInteriorUploadBuffer == nullptr) {
        return false;
    }
    return uploadBufferWithinCommandBuffer(
        resources.gpuDevice,
        commandBuffer,
        resources.surfaceAnchorInteriorBuffer,
        resources.surfaceAnchorInteriorUploadBuffer,
        &anchorInteriorColumn,
        static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn))
    );
}

bool sampleAuthoritativeGpuOriginSurfaceFoot(
    const GpuSimulationResources& resources,
    double planetReferenceFluidDepthMeters,
    float& outFootHeightMeters,
    float& outFootSolidFraction
) noexcept {
    if (resources.gpuDevice == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceDownloadBuffer == nullptr) {
        return false;
    }

    const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]);
    const double halfSpan = 256.0 * spacing;
    const double continuousEast =
        (resources.domainShiftRemainderEastMeters[0U] + halfSpan) / spacing - 0.5;
    const double continuousNorth =
        (resources.domainShiftRemainderNorthMeters[0U] + halfSpan) / spacing - 0.5;
    const std::uint32_t east0 = static_cast<std::uint32_t>(std::clamp(static_cast<int>(std::floor(continuousEast)), 0, 510));
    const std::uint32_t north0 = static_cast<std::uint32_t>(std::clamp(static_cast<int>(std::floor(continuousNorth)), 0, 510));
    const double weightEast = std::clamp(continuousEast - static_cast<double>(east0), 0.0, 1.0);
    const double weightNorth = std::clamp(continuousNorth - static_cast<double>(north0), 0.0, 1.0);

    constexpr std::uint32_t kCellBytes = static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    constexpr std::uint32_t kRowPairBytes = 2U * kCellBytes;
    const std::uint32_t row0OffsetBytes =
        (north0 * engine::gpu::gpuSurfaceDomainDimension + east0) * kCellBytes;
    const std::uint32_t row1OffsetBytes =
        ((north0 + 1U) * engine::gpu::gpuSurfaceDomainDimension + east0) * kCellBytes;

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUBuffer* activeBuffer = resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex];
    SDL_GPUBufferRegion row0Source{activeBuffer, row0OffsetBytes, kRowPairBytes};
    SDL_GPUTransferBufferLocation row0Destination{resources.surfaceDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &row0Source, &row0Destination);

    SDL_GPUBufferRegion row1Source{activeBuffer, row1OffsetBytes, kRowPairBytes};
    SDL_GPUTransferBufferLocation row1Destination{resources.surfaceDownloadBuffer, kRowPairBytes};
    SDL_DownloadFromGPUBuffer(copyPass, &row1Source, &row1Destination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);

    void* mapped = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer, false);
    if (mapped == nullptr) {
        return false;
    }
    std::array<engine::gpu::GpuSurfaceCellState, 4U> cells{};
    std::memcpy(cells.data(), mapped, 4U * kCellBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer);

    const float planetRefDepth = static_cast<float>(planetReferenceFluidDepthMeters);
    const float domain0RefDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    auto evalCellHeight = [&](const engine::gpu::GpuSurfaceCellState& cell) noexcept -> double {
        const double planetOffset =
            (cell.thermalColumnDepthMeters > 0.0f && planetRefDepth > 0.0f)
                ? static_cast<double>(cell.thermalColumnDepthMeters - planetRefDepth)
                : 0.0;
        const double fluidDepth = std::max(static_cast<double>(cell.fluidDepthMeters), 1.0e-3);
        return static_cast<double>(cell.bedrockElevationMeters) + planetOffset +
               (fluidDepth - static_cast<double>(domain0RefDepth));
    };

    const double w00 = (1.0 - weightEast) * (1.0 - weightNorth);
    const double w10 = weightEast * (1.0 - weightNorth);
    const double w01 = (1.0 - weightEast) * weightNorth;
    const double w11 = weightEast * weightNorth;
    outFootHeightMeters = static_cast<float>(
        w00 * evalCellHeight(cells[0]) +
        w10 * evalCellHeight(cells[1]) +
        w01 * evalCellHeight(cells[2]) +
        w11 * evalCellHeight(cells[3])
    );
    outFootSolidFraction = static_cast<float>(
        w00 * static_cast<double>(cells[0].solidFraction) +
        w10 * static_cast<double>(cells[1].solidFraction) +
        w01 * static_cast<double>(cells[2].solidFraction) +
        w11 * static_cast<double>(cells[3].solidFraction)
    );
    return true;
}

} // namespace derivean::render::simulation
