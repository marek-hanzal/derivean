#include "planet/fn/UploadPlanetReset.hpp"
#include <cstring>

namespace derivean::render::simulation {

bool uploadPlanetResetStateWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetPlanetBufferIndex,
    std::span<const engine::gpu::GpuPlanetCellState> planetCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates
) noexcept {
    if (commandBuffer == nullptr ||
        resources.gpuDevice == nullptr ||
        targetPlanetBufferIndex >= resources.planetCellStateBuffers.size() ||
        targetPlanetBufferIndex >= resources.planetMantleLayerBuffers.size() ||
        resources.planetCellStateBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.planetUploadStagingBuffer == nullptr ||
        resources.planetMantleLayerUploadStagingBuffer == nullptr ||
        resources.planetCellCount == 0U ||
        planetCellStates.size() != resources.planetCellCount ||
        planetMantleLayerStates.size() != resources.planetCellCount) {
        return false;
    }

    const std::uint32_t planetCellByteCount =
        static_cast<std::uint32_t>(planetCellStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        static_cast<std::uint32_t>(planetMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState));
    // Stage both payloads before recording either copy so a mapping failure can be retried.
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

    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::simulation
