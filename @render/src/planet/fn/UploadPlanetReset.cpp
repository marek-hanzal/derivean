#include "planet/fn/UploadPlanetReset.hpp"
#include <cstring>

namespace derivean::render::simulation {

bool uploadPlanetResetStateWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetPlanetBufferIndex,
    std::uint32_t targetAtmosphereBufferIndex,
    std::uint32_t targetAtmosphereTracerBufferIndex,
    std::span<const engine::gpu::GpuPlanetCellState> planetCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> planetAtmosphereCellStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStates
) noexcept {
    if (commandBuffer == nullptr ||
        resources.gpuDevice == nullptr ||
        targetPlanetBufferIndex >= resources.planetCellStateBuffers.size() ||
        targetPlanetBufferIndex >= resources.planetMantleLayerBuffers.size() ||
        targetAtmosphereBufferIndex >= resources.planetAtmosphereCellStateBuffers.size() ||
        targetAtmosphereTracerBufferIndex >= resources.planetAtmosphereTracerCellStateBuffers.size() ||
        resources.planetCellStateBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.planetAtmosphereCellStateBuffers[targetAtmosphereBufferIndex] == nullptr ||
        resources.planetAtmosphereTracerCellStateBuffers[targetAtmosphereTracerBufferIndex] == nullptr ||
        resources.planetUploadStagingBuffer == nullptr ||
        resources.planetMantleLayerUploadStagingBuffer == nullptr ||
        resources.planetAtmosphereUploadStagingBuffer == nullptr ||
        resources.planetAtmosphereTracerUploadStagingBuffer == nullptr ||
        resources.planetCellCount == 0U ||
        planetCellStates.size() != resources.planetCellCount ||
        planetMantleLayerStates.size() != resources.planetCellCount ||
        planetAtmosphereCellStates.size() != resources.planetCellCount ||
        planetAtmosphereTracerCellStates.size() != resources.planetCellCount) {
        return false;
    }

    const std::uint32_t planetCellByteCount =
        static_cast<std::uint32_t>(planetCellStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        static_cast<std::uint32_t>(planetMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState));
    const std::uint32_t atmosphereByteCount = static_cast<std::uint32_t>(
        planetAtmosphereCellStates.size() * sizeof(engine::gpu::GpuPlanetAtmosphereCellState)
    );
    const std::uint32_t tracerByteCount = static_cast<std::uint32_t>(
        planetAtmosphereTracerCellStates.size() * sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState)
    );
    // Stage all four payloads before recording any copy so a mapping failure can be retried.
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

    void* mappedAtmosphereCells = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.planetAtmosphereUploadStagingBuffer, true
    );
    if (mappedAtmosphereCells == nullptr) {
        return false;
    }
    std::memcpy(mappedAtmosphereCells, planetAtmosphereCellStates.data(), atmosphereByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetAtmosphereUploadStagingBuffer);

    void* mappedTracerCells = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.planetAtmosphereTracerUploadStagingBuffer, true
    );
    if (mappedTracerCells == nullptr) {
        return false;
    }
    std::memcpy(mappedTracerCells, planetAtmosphereTracerCellStates.data(), tracerByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetAtmosphereTracerUploadStagingBuffer);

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

    SDL_GPUTransferBufferLocation atmosphereSource{resources.planetAtmosphereUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion atmosphereDestination{
        resources.planetAtmosphereCellStateBuffers[targetAtmosphereBufferIndex], 0U, atmosphereByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &atmosphereSource, &atmosphereDestination, false);

    SDL_GPUTransferBufferLocation tracerSource{resources.planetAtmosphereTracerUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion tracerDestination{
        resources.planetAtmosphereTracerCellStateBuffers[targetAtmosphereTracerBufferIndex], 0U, tracerByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &tracerSource, &tracerDestination, false);

    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::simulation
