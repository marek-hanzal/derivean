#include "planet/fn/TransferPlanetAtmosphereSnapshot.hpp"

#include <cstring>
#include <memory>

namespace derivean::render::simulation {

namespace {

bool copyThreeTransferBuffersAtomically(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUTransferBuffer* planetDownloadBuffer,
    SDL_GPUTransferBuffer* mantleDownloadBuffer,
    SDL_GPUTransferBuffer* atmosphereDownloadBuffer,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount,
    void* destinationAtmosphereCellData,
    std::uint32_t atmosphereCellByteCount
) noexcept {
    if (gpuDevice == nullptr ||
        planetDownloadBuffer == nullptr ||
        mantleDownloadBuffer == nullptr ||
        atmosphereDownloadBuffer == nullptr ||
        destinationPlanetCellData == nullptr ||
        destinationMantleLayerData == nullptr ||
        destinationAtmosphereCellData == nullptr ||
        planetCellByteCount == 0U ||
        mantleLayerByteCount == 0U ||
        atmosphereCellByteCount == 0U) {
        return false;
    }

    void* mappedPlanetCellPointer = SDL_MapGPUTransferBuffer(gpuDevice, planetDownloadBuffer, false);
    if (mappedPlanetCellPointer == nullptr) {
        return false;
    }
    void* mappedMantleLayerPointer = SDL_MapGPUTransferBuffer(gpuDevice, mantleDownloadBuffer, false);
    if (mappedMantleLayerPointer == nullptr) {
        SDL_UnmapGPUTransferBuffer(gpuDevice, planetDownloadBuffer);
        return false;
    }
    void* mappedAtmospherePointer = SDL_MapGPUTransferBuffer(gpuDevice, atmosphereDownloadBuffer, false);
    if (mappedAtmospherePointer == nullptr) {
        SDL_UnmapGPUTransferBuffer(gpuDevice, mantleDownloadBuffer);
        SDL_UnmapGPUTransferBuffer(gpuDevice, planetDownloadBuffer);
        return false;
    }

    std::memcpy(destinationPlanetCellData, mappedPlanetCellPointer, planetCellByteCount);
    std::memcpy(destinationMantleLayerData, mappedMantleLayerPointer, mantleLayerByteCount);
    std::memcpy(destinationAtmosphereCellData, mappedAtmospherePointer, atmosphereCellByteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, atmosphereDownloadBuffer);
    SDL_UnmapGPUTransferBuffer(gpuDevice, mantleDownloadBuffer);
    SDL_UnmapGPUTransferBuffer(gpuDevice, planetDownloadBuffer);
    return true;
}

} // namespace

bool copyDownloadedPlanetStateMantleAndAtmosphere(
    const GpuSimulationResources& resources,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount,
    void* destinationAtmosphereCellData,
    std::uint32_t atmosphereCellByteCount
) noexcept {
    return copyThreeTransferBuffersAtomically(
        resources.gpuDevice,
        resources.planetDownloadBuffer,
        resources.planetMantleLayerDownloadBuffer,
        resources.planetAtmosphereDownloadBuffer,
        destinationPlanetCellData,
        planetCellByteCount,
        destinationMantleLayerData,
        mantleLayerByteCount,
        destinationAtmosphereCellData,
        atmosphereCellByteCount
    );
}

bool downloadPlanetStateMantleAndAtmosphereBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t planetBufferIndex,
    std::uint32_t atmosphereBufferIndex,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount,
    void* destinationAtmosphereCellData,
    std::uint32_t atmosphereCellByteCount
) noexcept {
    if (resources.gpuDevice == nullptr ||
        destinationPlanetCellData == nullptr ||
        destinationMantleLayerData == nullptr ||
        destinationAtmosphereCellData == nullptr ||
        planetCellByteCount == 0U ||
        mantleLayerByteCount == 0U ||
        atmosphereCellByteCount == 0U ||
        planetBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        atmosphereBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetCellStateBuffers[planetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[planetBufferIndex] == nullptr ||
        resources.planetAtmosphereCellStateBuffers[atmosphereBufferIndex] == nullptr) {
        return false;
    }

    const auto releaseTransferBuffer = [gpuDevice = resources.gpuDevice](SDL_GPUTransferBuffer* transferBuffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privatePlanetBuffer{nullptr, releaseTransferBuffer};
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privateMantleBuffer{nullptr, releaseTransferBuffer};
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privateAtmosphereBuffer{nullptr, releaseTransferBuffer};

    SDL_GPUTransferBuffer* planetDownloadBuffer = resources.planetDownloadBuffer;
    SDL_GPUTransferBuffer* mantleDownloadBuffer = resources.planetMantleLayerDownloadBuffer;
    SDL_GPUTransferBuffer* atmosphereDownloadBuffer = resources.planetAtmosphereDownloadBuffer;
    if (resources.pendingPlanetReadbackFence != nullptr || resources.recordedPlanetReadback.has_value()) {
        const SDL_GPUTransferBufferCreateInfo planetDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, planetCellByteCount, 0U};
        const SDL_GPUTransferBufferCreateInfo mantleDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, mantleLayerByteCount, 0U};
        const SDL_GPUTransferBufferCreateInfo atmosphereDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, atmosphereCellByteCount, 0U};
        privatePlanetBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &planetDescription));
        privateMantleBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &mantleDescription));
        privateAtmosphereBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &atmosphereDescription));
        planetDownloadBuffer = privatePlanetBuffer.get();
        mantleDownloadBuffer = privateMantleBuffer.get();
        atmosphereDownloadBuffer = privateAtmosphereBuffer.get();
    }
    if (planetDownloadBuffer == nullptr || mantleDownloadBuffer == nullptr || atmosphereDownloadBuffer == nullptr) {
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
    const SDL_GPUBufferRegion planetSource{resources.planetCellStateBuffers[planetBufferIndex], 0U, planetCellByteCount};
    const SDL_GPUTransferBufferLocation planetDestination{planetDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &planetSource, &planetDestination);

    const SDL_GPUBufferRegion mantleSource{resources.planetMantleLayerBuffers[planetBufferIndex], 0U, mantleLayerByteCount};
    const SDL_GPUTransferBufferLocation mantleDestination{mantleDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &mantleSource, &mantleDestination);

    const SDL_GPUBufferRegion atmosphereSource{resources.planetAtmosphereCellStateBuffers[atmosphereBufferIndex], 0U, atmosphereCellByteCount};
    const SDL_GPUTransferBufferLocation atmosphereDestination{atmosphereDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &atmosphereSource, &atmosphereDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool copyCompleted = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);

    return copyCompleted && copyThreeTransferBuffersAtomically(
        resources.gpuDevice,
        planetDownloadBuffer,
        mantleDownloadBuffer,
        atmosphereDownloadBuffer,
        destinationPlanetCellData,
        planetCellByteCount,
        destinationMantleLayerData,
        mantleLayerByteCount,
        destinationAtmosphereCellData,
        atmosphereCellByteCount
    );
}

bool downloadPlanetAtmosphereStateBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t planetBufferIndex,
    void* destinationAtmosphereCellData,
    std::uint32_t atmosphereCellByteCount
) noexcept {
    if (resources.gpuDevice == nullptr ||
        destinationAtmosphereCellData == nullptr ||
        atmosphereCellByteCount == 0U ||
        planetBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetAtmosphereCellStateBuffers[planetBufferIndex] == nullptr) {
        return false;
    }

    const auto releaseTransferBuffer = [gpuDevice = resources.gpuDevice](SDL_GPUTransferBuffer* transferBuffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privateAtmosphereBuffer{
        nullptr, releaseTransferBuffer
    };
    SDL_GPUTransferBuffer* atmosphereDownloadBuffer = resources.planetAtmosphereDownloadBuffer;
    if (resources.pendingPlanetReadbackFence != nullptr || resources.recordedPlanetReadback.has_value()) {
        const SDL_GPUTransferBufferCreateInfo atmosphereDescription{
            SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, atmosphereCellByteCount, 0U
        };
        privateAtmosphereBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &atmosphereDescription));
        atmosphereDownloadBuffer = privateAtmosphereBuffer.get();
    }
    if (atmosphereDownloadBuffer == nullptr) {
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
    const SDL_GPUBufferRegion atmosphereSource{
        resources.planetAtmosphereCellStateBuffers[planetBufferIndex], 0U, atmosphereCellByteCount
    };
    const SDL_GPUTransferBufferLocation atmosphereDestination{atmosphereDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &atmosphereSource, &atmosphereDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool copyCompleted = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    if (!copyCompleted) {
        return false;
    }

    void* mappedAtmospherePointer = SDL_MapGPUTransferBuffer(resources.gpuDevice, atmosphereDownloadBuffer, false);
    if (mappedAtmospherePointer == nullptr) {
        return false;
    }
    std::memcpy(destinationAtmosphereCellData, mappedAtmospherePointer, atmosphereCellByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, atmosphereDownloadBuffer);
    return true;
}

} // namespace derivean::render::simulation
