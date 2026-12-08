#include "planet/fn/TransferPlanetSnapshot.hpp"
#include <cstring>
#include <memory>

namespace derivean::render::simulation {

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

} // namespace derivean::render::simulation
