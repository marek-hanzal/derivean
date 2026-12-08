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

    releaseBufferIfValid(device, resources.materialTableBuffer);
    releaseBufferIfValid(device, resources.planetEdgeBuffer);
    releaseBufferIfValid(device, resources.planetTopologyBuffer);
    releaseBufferIfValid(device, resources.planetDelaunayTopologyBuffer);
    releaseBufferIfValid(device, resources.planetGlobeVertexBuffer);
    releaseBufferIfValid(device, resources.orbitalGlobeBoundsBuffer);
    releaseBufferIfValid(device, resources.planetEdgeFluxBuffer);
    releaseBufferIfValid(device, resources.planetAtmosphereEdgeFluxBuffer);
    releaseBufferIfValid(device, resources.planetAtmosphereStageBuffer);
    releaseBufferIfValid(device, resources.planetAtmospherePeakWaveSpeedBuffer);
    releaseBufferIfValid(device, resources.planetAtmosphereTracerEdgeFluxBuffer);
    releaseBufferIfValid(device, resources.planetAtmosphereTracerLimiterBuffer);
    releaseBufferIfValid(device, resources.planetAtmosphereTracerStageBuffer);
    for (SDL_GPUBuffer*& planetCellBuffer : resources.planetCellStateBuffers) {
        releaseBufferIfValid(device, planetCellBuffer);
    }
    for (SDL_GPUBuffer*& planetMantleBuffer : resources.planetMantleLayerBuffers) {
        releaseBufferIfValid(device, planetMantleBuffer);
    }
    for (SDL_GPUBuffer*& planetAtmosphereBuffer : resources.planetAtmosphereCellStateBuffers) {
        releaseBufferIfValid(device, planetAtmosphereBuffer);
    }
    for (SDL_GPUBuffer*& planetAtmosphereTracerBuffer : resources.planetAtmosphereTracerCellStateBuffers) {
        releaseBufferIfValid(device, planetAtmosphereTracerBuffer);
    }
    releaseBufferIfValid(device, resources.planetMantleDiffusionStencilBuffer);
    releaseBufferIfValid(device, resources.planetMantleDiffusionFirstTermBuffer);
    for (SDL_GPUBuffer*& termBuffer : resources.planetMantleDiffusionTermBuffers) {
        releaseBufferIfValid(device, termBuffer);
    }
    releaseBufferIfValid(device, resources.planetMantleDiffusionAccumulationBuffer);
    releaseTransferIfValid(device, resources.planetUploadStagingBuffer);
    releaseTransferIfValid(device, resources.planetMantleLayerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.planetAtmosphereUploadStagingBuffer);
    releaseTransferIfValid(device, resources.planetAtmospherePeakWaveSpeedZeroUploadBuffer);
    releaseTransferIfValid(device, resources.planetAtmosphereTracerUploadStagingBuffer);
    releaseTransferIfValid(device, resources.planetDownloadBuffer);
    releaseTransferIfValid(device, resources.planetMantleLayerDownloadBuffer);
    releaseTransferIfValid(device, resources.planetAtmosphereDownloadBuffer);
    releaseTransferIfValid(device, resources.planetAtmospherePeakWaveSpeedDownloadBuffer);
    releaseTransferIfValid(device, resources.planetAtmosphereTracerDownloadBuffer);
    resources = {};
}
} // namespace derivean::render::simulation
