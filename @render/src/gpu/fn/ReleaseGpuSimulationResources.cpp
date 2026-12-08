#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"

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
    if (SDL_GPUFence* jumpFence = resources.pendingOrbitalTimeJumpFence) {
        resources.pendingOrbitalTimeJumpFence = nullptr;
        if (!isSubmissionFenceReferenced(resources, jumpFence)) {
            SDL_ReleaseGPUFence(device, jumpFence);
        }
    }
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

} // namespace derivean::render::simulation
