// Cohesive SDL_GPU buffer/transfer lifecycle, atomic single-pass joint reset uploads, atomic dual-buffer planet+mantle readback mapping, and surface/ledger/interior transfer helpers (825 lines).
#include "simulation/fn/GpuTransferOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>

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
    for (const PendingReplayTimingSubmission& timingSubmission : resources.pendingReplayTimingSubmissions) {
        SDL_GPUFence* timingFence = timingSubmission.submissionFence;
        if (timingFence == nullptr || timingFence == resources.pendingPlanetReadbackFence) {
            continue;
        }
        bool isReferencedByProbe = false;
        for (std::size_t slot = 0U; slot < GpuSimulationResources::kProbeRingSlotCount; ++slot) {
            if (resources.probeFences[slot] == timingFence) {
                isReferencedByProbe = true;
                break;
            }
        }
        if (!isReferencedByProbe) {
            SDL_ReleaseGPUFence(device, timingFence);
        }
    }
    resources.pendingReplayTimingSubmissions.clear();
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
    for (SDL_GPUFence* retiredFence : resources.pendingRetiredSubmissionFences) {
        if (retiredFence != nullptr) {
            SDL_ReleaseGPUFence(device, retiredFence);
        }
    }
    resources.pendingRetiredSubmissionFences.clear();
    resources.recordedPlanetReadback.reset();

    // Compute pipelines are owned by GraphicsDevice's pipeline cache.
    resources.planetEdgeFluxPipeline = nullptr;
    resources.planetCellUpdatePipeline = nullptr;
    resources.planetRadiativeJumpPipeline = nullptr;
    resources.planetMantleDiffusionInitializePipeline = nullptr;
    resources.planetMantleDiffusionStepPipeline = nullptr;
    resources.surfaceFluidStepPipeline = nullptr;
    resources.surfaceFluidStepDualPipeline = nullptr;
    resources.surfaceInitializeDomainsPipeline = nullptr;
    resources.surfaceRadiativeJumpPipeline = nullptr;
    resources.surfaceAnchorInteriorStepPipeline = nullptr;
    resources.surfaceFluidCouplePipeline = nullptr;
    resources.surfaceCouplingRefluxPipeline = nullptr;
    resources.surfaceFluidShiftPipeline = nullptr;
    resources.surfaceApplyModificationPipeline = nullptr;
    resources.surfaceCompositePersistentSitePipeline = nullptr;
    resources.surfaceLedgerAccumulatePipeline = nullptr;
    resources.surfaceProbePipeline = nullptr;

    releaseBufferIfValid(device, resources.materialTableBuffer);
    releaseBufferIfValid(device, resources.planetEdgeBuffer);
    releaseBufferIfValid(device, resources.planetTopologyBuffer);
    releaseBufferIfValid(device, resources.planetGlobeVertexBuffer);
    releaseBufferIfValid(device, resources.orbitalGlobeBoundsBuffer);
    releaseBufferIfValid(device, resources.planetEdgeFluxBuffer);
    for (SDL_GPUBuffer*& planetCellBuffer : resources.planetCellStateBuffers) {
        releaseBufferIfValid(device, planetCellBuffer);
    }
    for (SDL_GPUBuffer*& planetMantleBuffer : resources.planetMantleLayerBuffers) {
        releaseBufferIfValid(device, planetMantleBuffer);
    }
    releaseBufferIfValid(device, resources.planetMantleDiffusionStencilBuffer);
    releaseBufferIfValid(device, resources.planetMantleDiffusionFirstTermBuffer);
    for (SDL_GPUBuffer*& termBuffer : resources.planetMantleDiffusionTermBuffers) {
        releaseBufferIfValid(device, termBuffer);
    }
    releaseBufferIfValid(device, resources.planetMantleDiffusionAccumulationBuffer);
    resources.planetLaplacianSpectralBoundPerSquareMeter = 0.0;
    resources.planetMantleDiffusionChebyshevCache = PlanetMantleDiffusionChebyshevCache{};
    for (SDL_GPUBuffer*& surfaceCellBuffer : resources.surfaceCellStateBuffers) {
        releaseBufferIfValid(device, surfaceCellBuffer);
    }
    releaseBufferIfValid(device, resources.groupFluxScratchBuffer);
    for (SDL_GPUBuffer*& ledgerBuffer : resources.domainBoundaryLedgerBuffers) {
        releaseBufferIfValid(device, ledgerBuffer);
    }
    releaseBufferIfValid(device, resources.domainBoundaryLedgerScratchBuffer);
    releaseBufferIfValid(device, resources.probeOutputBuffer);
    releaseBufferIfValid(device, resources.surfacePlanetPatchBuffer);
    releaseBufferIfValid(device, resources.probeHorizonSeamPatchBuffer);
    for (SDL_GPUBuffer*& anchorInteriorBuffer : resources.surfaceAnchorInteriorBuffers) {
        releaseBufferIfValid(device, anchorInteriorBuffer);
    }

    releaseTransferIfValid(device, resources.planetUploadStagingBuffer);
    releaseTransferIfValid(device, resources.planetMantleLayerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.surfaceUploadStagingBuffer);
    releaseTransferIfValid(device, resources.ledgerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.surfacePlanetPatchUploadBuffer);
    releaseTransferIfValid(device, resources.probeHorizonSeamPatchUploadBuffer);
    releaseTransferIfValid(device, resources.surfaceAnchorInteriorUploadBuffer);
    resources.probeHorizonSeamPatchCache = {};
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
    std::uint32_t byteCount,
    bool cycleDestinationBuffer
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
    SDL_UploadToGPUBuffer(copyPass, &transferSource, &bufferDestination, cycleDestinationBuffer);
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
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUBufferRegion sourceRegion{sourceBuffer, 0U, byteCount};
    SDL_GPUTransferBufferLocation destinationLocation{downloadStagingBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool completed = SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(gpuDevice, fence);
    if (!completed) {
        return false;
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

namespace {

bool copyPlanetAndMantleFromTransferBuffers(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUTransferBuffer* planetDownloadBuffer,
    SDL_GPUTransferBuffer* mantleDownloadBuffer,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept {
    if (gpuDevice == nullptr ||
        planetDownloadBuffer == nullptr ||
        mantleDownloadBuffer == nullptr ||
        destinationPlanetCellData == nullptr ||
        destinationMantleLayerData == nullptr ||
        planetCellByteCount == 0U ||
        mantleLayerByteCount == 0U) {
        return false;
    }

    // Map both download transfer buffers before copying either payload so a failure on either map
    // leaves both destination buffers untouched and unmaps any acquired handle cleanly (#142).
    void* mappedPlanetCellPointer = SDL_MapGPUTransferBuffer(gpuDevice, planetDownloadBuffer, false);
    if (mappedPlanetCellPointer == nullptr) {
        return false;
    }

    void* mappedMantleLayerPointer = SDL_MapGPUTransferBuffer(gpuDevice, mantleDownloadBuffer, false);
    if (mappedMantleLayerPointer == nullptr) {
        SDL_UnmapGPUTransferBuffer(gpuDevice, planetDownloadBuffer);
        return false;
    }

    std::memcpy(destinationPlanetCellData, mappedPlanetCellPointer, planetCellByteCount);
    std::memcpy(destinationMantleLayerData, mappedMantleLayerPointer, mantleLayerByteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, mantleDownloadBuffer);
    SDL_UnmapGPUTransferBuffer(gpuDevice, planetDownloadBuffer);
    return true;
}

} // namespace

bool copyDownloadedPlanetStateAndMantle(
    const GpuSimulationResources& resources,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept {
    return copyPlanetAndMantleFromTransferBuffers(
        resources.gpuDevice, resources.planetDownloadBuffer, resources.planetMantleLayerDownloadBuffer,
        destinationPlanetCellData, planetCellByteCount, destinationMantleLayerData, mantleLayerByteCount
    );
}

bool downloadPlanetStateAndMantleBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t planetBufferIndex,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept {
    if (resources.gpuDevice == nullptr ||
        destinationPlanetCellData == nullptr ||
        destinationMantleLayerData == nullptr ||
        planetCellByteCount == 0U ||
        mantleLayerByteCount == 0U ||
        planetBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetCellStateBuffers[planetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[planetBufferIndex] == nullptr) {
        return false;
    }

    // Recorded or submitted asynchronous copies own the shared staging until publication or cancellation.
    // A blocking inspection must preserve those bytes and their publication metadata.
    const auto releaseTransferBuffer = [gpuDevice = resources.gpuDevice](SDL_GPUTransferBuffer* transferBuffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privatePlanetBuffer{
        nullptr, releaseTransferBuffer
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privateMantleBuffer{
        nullptr, releaseTransferBuffer
    };
    SDL_GPUTransferBuffer* planetDownloadBuffer = resources.planetDownloadBuffer;
    SDL_GPUTransferBuffer* mantleDownloadBuffer = resources.planetMantleLayerDownloadBuffer;
    if (resources.pendingPlanetReadbackFence != nullptr || resources.recordedPlanetReadback.has_value()) {
        const SDL_GPUTransferBufferCreateInfo planetDownloadDescription{
            SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, planetCellByteCount, 0U
        };
        const SDL_GPUTransferBufferCreateInfo mantleDownloadDescription{
            SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, mantleLayerByteCount, 0U
        };
        privatePlanetBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &planetDownloadDescription));
        privateMantleBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &mantleDownloadDescription));
        planetDownloadBuffer = privatePlanetBuffer.get();
        mantleDownloadBuffer = privateMantleBuffer.get();
    }
    if (planetDownloadBuffer == nullptr || mantleDownloadBuffer == nullptr) {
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
        resources.planetCellStateBuffers[planetBufferIndex], 0U, planetCellByteCount
    };
    SDL_GPUTransferBufferLocation planetDestination{planetDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &planetSource, &planetDestination);

    SDL_GPUBufferRegion mantleSource{
        resources.planetMantleLayerBuffers[planetBufferIndex], 0U, mantleLayerByteCount
    };
    SDL_GPUTransferBufferLocation mantleDestination{mantleDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &mantleSource, &mantleDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool copyCompleted = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);

    return copyCompleted && copyPlanetAndMantleFromTransferBuffers(
        resources.gpuDevice,
        planetDownloadBuffer,
        mantleDownloadBuffer,
        destinationPlanetCellData,
        planetCellByteCount,
        destinationMantleLayerData,
        mantleLayerByteCount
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

bool uploadPlanetResetStateWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetPlanetBufferIndex,
    std::uint32_t targetAnchorInteriorBufferIndex,
    std::span<const engine::gpu::GpuPlanetCellState> planetCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    bool includeSurfaceResetPayloads,
    std::uint32_t targetBoundaryLedgerBufferIndex,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>* boundaryLedger,
    const engine::gpu::SurfacePlanetSpatialPatch* surfacePlanetSpatialPatch
) noexcept {
    if (commandBuffer == nullptr ||
        resources.gpuDevice == nullptr ||
        targetPlanetBufferIndex >= resources.planetCellStateBuffers.size() ||
        targetPlanetBufferIndex >= resources.planetMantleLayerBuffers.size() ||
        targetAnchorInteriorBufferIndex >= resources.surfaceAnchorInteriorBuffers.size() ||
        resources.planetCellStateBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.surfaceAnchorInteriorBuffers[targetAnchorInteriorBufferIndex] == nullptr ||
        resources.planetUploadStagingBuffer == nullptr ||
        resources.planetMantleLayerUploadStagingBuffer == nullptr ||
        resources.surfaceAnchorInteriorUploadBuffer == nullptr ||
        resources.planetCellCount == 0U ||
        planetCellStates.size() != resources.planetCellCount ||
        planetMantleLayerStates.size() != resources.planetCellCount) {
        return false;
    }

    const bool hasSpatialPatch =
        includeSurfaceResetPayloads &&
        (surfacePlanetSpatialPatch != nullptr) &&
        surfacePlanetSpatialPatch->hasSpatialSamples &&
        (surfacePlanetSpatialPatch->triangleCount > 0U);
    const std::uint32_t patchTriangleCount = hasSpatialPatch
        ? std::min(surfacePlanetSpatialPatch->triangleCount, engine::gpu::kMaxSurfacePlanetPatchTriangles)
        : 0U;
    const std::uint32_t spatialPatchByteCount =
        patchTriangleCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfacePlanetDelaunayTriangle));

    if (includeSurfaceResetPayloads) {
        if (boundaryLedger == nullptr ||
            targetBoundaryLedgerBufferIndex >= resources.domainBoundaryLedgerBuffers.size() ||
            resources.domainBoundaryLedgerBuffers[targetBoundaryLedgerBufferIndex] == nullptr ||
            resources.ledgerUploadStagingBuffer == nullptr) {
            return false;
        }
        if (hasSpatialPatch &&
            (resources.surfacePlanetPatchBuffer == nullptr ||
             resources.surfacePlanetPatchUploadBuffer == nullptr ||
             spatialPatchByteCount == 0U)) {
            return false;
        }
    }

    const std::uint32_t planetCellByteCount =
        static_cast<std::uint32_t>(planetCellStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        static_cast<std::uint32_t>(planetMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState));
    const std::uint32_t anchorInteriorByteCount =
        static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));
    const std::uint32_t boundaryLedgerByteCount =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));

    // Stage every required payload before opening any copy pass so a staging-map failure on planet,
    // mantle, anchor interior, surface boundary ledger, or spatial patch records zero GPU copy
    // commands and leaves every live GPU buffer and reset flag untouched (#134).
    void* mappedPlanetCells = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.planetUploadStagingBuffer, true
    );
    if (mappedPlanetCells == nullptr) {
        return false;
    }
    std::memcpy(mappedPlanetCells, planetCellStates.data(), planetCellByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetUploadStagingBuffer);

    void* mappedMantleLayers = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.planetMantleLayerUploadStagingBuffer, true
    );
    if (mappedMantleLayers == nullptr) {
        return false;
    }
    std::memcpy(mappedMantleLayers, planetMantleLayerStates.data(), mantleLayerByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetMantleLayerUploadStagingBuffer);

    void* mappedAnchorInterior = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer, true
    );
    if (mappedAnchorInterior == nullptr) {
        return false;
    }
    std::memcpy(mappedAnchorInterior, &anchorInteriorColumn, anchorInteriorByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer);

    if (includeSurfaceResetPayloads) {
        void* mappedBoundaryLedger = SDL_MapGPUTransferBuffer(
            resources.gpuDevice, resources.ledgerUploadStagingBuffer, true
        );
        if (mappedBoundaryLedger == nullptr) {
            return false;
        }
        std::memcpy(mappedBoundaryLedger, boundaryLedger->data(), boundaryLedgerByteCount);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.ledgerUploadStagingBuffer);

        if (hasSpatialPatch) {
            void* mappedSpatialPatch = SDL_MapGPUTransferBuffer(
                resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer, true
            );
            if (mappedSpatialPatch == nullptr) {
                return false;
            }
            std::memcpy(mappedSpatialPatch, surfacePlanetSpatialPatch->triangles.data(), spatialPatchByteCount);
            SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer);
        }
    }

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }

    // Disable destination buffer cycling on every reset upload so cancelling or failing to submit
    // `commandBuffer` (including executed-command-buffer null-fence rollbacks) never swaps out or
    // overwrites the committed active GPU buffer handles (#134).
    SDL_GPUTransferBufferLocation planetCellSource{resources.planetUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion planetCellDestination{
        resources.planetCellStateBuffers[targetPlanetBufferIndex], 0U, planetCellByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &planetCellSource, &planetCellDestination, false);

    SDL_GPUTransferBufferLocation mantleLayerSource{resources.planetMantleLayerUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion mantleLayerDestination{
        resources.planetMantleLayerBuffers[targetPlanetBufferIndex], 0U, mantleLayerByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &mantleLayerSource, &mantleLayerDestination, false);

    SDL_GPUTransferBufferLocation anchorInteriorSource{resources.surfaceAnchorInteriorUploadBuffer, 0U};
    SDL_GPUBufferRegion anchorInteriorDestination{
        resources.surfaceAnchorInteriorBuffers[targetAnchorInteriorBufferIndex], 0U, anchorInteriorByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &anchorInteriorSource, &anchorInteriorDestination, false);

    if (includeSurfaceResetPayloads) {
        SDL_GPUTransferBufferLocation boundaryLedgerSource{resources.ledgerUploadStagingBuffer, 0U};
        SDL_GPUBufferRegion boundaryLedgerDestination{
            resources.domainBoundaryLedgerBuffers[targetBoundaryLedgerBufferIndex], 0U, boundaryLedgerByteCount
        };
        SDL_UploadToGPUBuffer(copyPass, &boundaryLedgerSource, &boundaryLedgerDestination, false);

        if (hasSpatialPatch) {
            SDL_GPUTransferBufferLocation spatialPatchSource{resources.surfacePlanetPatchUploadBuffer, 0U};
            SDL_GPUBufferRegion spatialPatchDestination{
                resources.surfacePlanetPatchBuffer, 0U, spatialPatchByteCount
            };
            SDL_UploadToGPUBuffer(copyPass, &spatialPatchSource, &spatialPatchDestination, false);
        }
    }

    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::simulation
