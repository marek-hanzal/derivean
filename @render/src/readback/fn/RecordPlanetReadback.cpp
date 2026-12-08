#include "readback/fn/RecordPlanetReadback.hpp"
#include "gpu/type/GpuSimulationResources.hpp"

namespace derivean::render::simulation {

void recordPlanetReadback(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    bool requestReadback
) {
    resources.deferredPlanetReadbackRequested = requestReadback || resources.deferredPlanetReadbackRequested;
    if (!resources.deferredPlanetReadbackRequested || resources.pendingPlanetReadbackFence != nullptr ||
        resources.planetCellCount == 0U || resources.planetDownloadBuffer == nullptr ||
        resources.planetMantleLayerDownloadBuffer == nullptr ||
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex] == nullptr) {
        return;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return;
    }
    const std::uint32_t planetBytes = resources.planetCellCount * sizeof(engine::gpu::GpuPlanetCellState);
    const std::uint32_t mantleBytes = resources.planetCellCount * sizeof(engine::gpu::GpuPlanetMantleLayerState);
    const SDL_GPUBufferRegion planetSource{
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex], 0U, planetBytes
    };
    const SDL_GPUBufferRegion mantleSource{
        resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex], 0U, mantleBytes
    };
    const SDL_GPUTransferBufferLocation planetDestination{resources.planetDownloadBuffer, 0U};
    const SDL_GPUTransferBufferLocation mantleDestination{resources.planetMantleLayerDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &planetSource, &planetDestination);
    SDL_DownloadFromGPUBuffer(copyPass, &mantleSource, &mantleDestination);
    SDL_EndGPUCopyPass(copyPass);

    resources.deferredPlanetReadbackRequested = false;
    resources.recordedPlanetReadback = PlanetReadbackMetadata{
        resources.gpuPlanetCommittedClock,
        resources.gpuPlanetCommittedStepCount,
        resources.planetContinuumStepDurationSeconds,
    };
}

} // namespace derivean::render::simulation
