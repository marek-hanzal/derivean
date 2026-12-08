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
        resources.planetAtmosphereDownloadBuffer == nullptr ||
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex] == nullptr ||
        resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex] == nullptr) {
        return;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return;
    }
    const std::uint32_t planetBytes = resources.planetCellCount * sizeof(engine::gpu::GpuPlanetCellState);
    const std::uint32_t mantleBytes = resources.planetCellCount * sizeof(engine::gpu::GpuPlanetMantleLayerState);
    const std::uint32_t atmosphereBytes =
        resources.planetCellCount * sizeof(engine::gpu::GpuPlanetAtmosphereCellState);
    const SDL_GPUBufferRegion planetSource{
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex], 0U, planetBytes
    };
    const SDL_GPUBufferRegion mantleSource{
        resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex], 0U, mantleBytes
    };
    const SDL_GPUBufferRegion atmosphereSource{
        resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex], 0U, atmosphereBytes
    };
    const SDL_GPUTransferBufferLocation planetDestination{resources.planetDownloadBuffer, 0U};
    const SDL_GPUTransferBufferLocation mantleDestination{resources.planetMantleLayerDownloadBuffer, 0U};
    const SDL_GPUTransferBufferLocation atmosphereDestination{resources.planetAtmosphereDownloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &planetSource, &planetDestination);
    SDL_DownloadFromGPUBuffer(copyPass, &mantleSource, &mantleDestination);
    SDL_DownloadFromGPUBuffer(copyPass, &atmosphereSource, &atmosphereDestination);
    const bool includesAtmospherePeakWaveSpeedTelemetry =
        resources.planetAtmospherePeakWaveSpeedTelemetryValid &&
        resources.planetAtmospherePeakWaveSpeedBuffer != nullptr &&
        resources.planetAtmospherePeakWaveSpeedDownloadBuffer != nullptr;
    if (includesAtmospherePeakWaveSpeedTelemetry) {
        const SDL_GPUBufferRegion waveSpeedSource{resources.planetAtmospherePeakWaveSpeedBuffer, 0U, 16U};
        const SDL_GPUTransferBufferLocation waveSpeedDestination{
            resources.planetAtmospherePeakWaveSpeedDownloadBuffer, 0U
        };
        SDL_DownloadFromGPUBuffer(copyPass, &waveSpeedSource, &waveSpeedDestination);
    }
    SDL_EndGPUCopyPass(copyPass);

    resources.deferredPlanetReadbackRequested = false;
    resources.recordedPlanetReadback = PlanetReadbackMetadata{
        resources.gpuPlanetCommittedClock,
        resources.gpuPlanetCommittedStepCount,
        resources.planetContinuumStepDurationSeconds,
        resources.planetAtmosphereDynamicsSubstepDurationSeconds,
        resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond,
        includesAtmospherePeakWaveSpeedTelemetry,
    };
}

} // namespace derivean::render::simulation
