#include "planet/fn/TransferPlanetAtmosphereTracerSnapshot.hpp"

#include <cstring>
#include <memory>

namespace derivean::render::simulation {

namespace {

bool copyTracerFromTransferBuffer(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUTransferBuffer* tracerDownloadBuffer,
    void* destinationTracerCellData,
    std::uint32_t tracerCellByteCount
) noexcept {
    if (gpuDevice == nullptr ||
        tracerDownloadBuffer == nullptr ||
        destinationTracerCellData == nullptr ||
        tracerCellByteCount == 0U) {
        return false;
    }
    void* mappedTracerPointer = SDL_MapGPUTransferBuffer(gpuDevice, tracerDownloadBuffer, false);
    if (mappedTracerPointer == nullptr) {
        return false;
    }
    std::memcpy(destinationTracerCellData, mappedTracerPointer, tracerCellByteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, tracerDownloadBuffer);
    return true;
}

} // namespace

bool copyDownloadedPlanetAtmosphereTracerState(
    const GpuSimulationResources& resources,
    void* destinationTracerCellData,
    std::uint32_t tracerCellByteCount
) noexcept {
    return copyTracerFromTransferBuffer(
        resources.gpuDevice,
        resources.planetAtmosphereTracerDownloadBuffer,
        destinationTracerCellData,
        tracerCellByteCount
    );
}

bool downloadPlanetAtmosphereTracerStateBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t tracerBufferIndex,
    void* destinationTracerCellData,
    std::uint32_t tracerCellByteCount
) noexcept {
    if (resources.gpuDevice == nullptr ||
        destinationTracerCellData == nullptr ||
        tracerCellByteCount == 0U ||
        tracerBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetAtmosphereTracerCellStateBuffers[tracerBufferIndex] == nullptr) {
        return false;
    }

    const auto releaseTransferBuffer = [gpuDevice = resources.gpuDevice](SDL_GPUTransferBuffer* transferBuffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privateTracerBuffer{
        nullptr, releaseTransferBuffer
    };
    SDL_GPUTransferBuffer* tracerDownloadBuffer = resources.planetAtmosphereTracerDownloadBuffer;
    if (resources.pendingPlanetReadbackFence != nullptr || resources.recordedPlanetReadback.has_value()) {
        const SDL_GPUTransferBufferCreateInfo tracerDownloadDescription{
            SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, tracerCellByteCount, 0U
        };
        privateTracerBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &tracerDownloadDescription));
        tracerDownloadBuffer = privateTracerBuffer.get();
    }
    if (tracerDownloadBuffer == nullptr) {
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
    const SDL_GPUBufferRegion tracerSource{
        resources.planetAtmosphereTracerCellStateBuffers[tracerBufferIndex], 0U, tracerCellByteCount
    };
    const SDL_GPUTransferBufferLocation tracerDestination{tracerDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &tracerSource, &tracerDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool copyCompleted = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);

    return copyCompleted && copyTracerFromTransferBuffer(
        resources.gpuDevice, tracerDownloadBuffer, destinationTracerCellData, tracerCellByteCount
    );
}

} // namespace derivean::render::simulation
