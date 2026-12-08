#include "gpu/fn/CreatePlanetAtmosphereTracerResources.hpp"

#include "gpu/fn/BuildGpuPlanetAtmosphereBuffers.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerEdgeFlux.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerLimiter.hpp"
#include "planet/fn/AtmosphereTracerMacroGuard.hpp"

#include <cstdint>

namespace derivean::render::simulation {

bool createPlanetAtmosphereTracerResources(
    const device::GraphicsDevice& graphicsDevice,
    const engine::world::SimulationWorldState& worldState,
    GpuSimulationResources& resources
) {
    resources.planetAtmosphereTracerEdgeFluxPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetAtmosphereTracerEdgeFlux.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    resources.planetAtmosphereTracerLimiterPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetAtmosphereTracerLimiter.comp",
        .readOnlyStorageBufferCount = 6U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    resources.planetAtmosphereTracerCellUpdatePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetAtmosphereTracerCellUpdate.comp",
        .readOnlyStorageBufferCount = 8U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 3U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    if (resources.planetAtmosphereTracerEdgeFluxPipeline == nullptr ||
        resources.planetAtmosphereTracerLimiterPipeline == nullptr ||
        resources.planetAtmosphereTracerCellUpdatePipeline == nullptr) {
        return false;
    }

    const auto initialTracerStates =
        engine::gpu::buildGpuPlanetInitialAtmosphereTracerCellStates(worldState.initialPlanetState);
    if (initialTracerStates.size() != resources.planetCellCount || resources.planetEdgeCount == 0U) {
        return false;
    }

    resources.planetAtmosphereTracerReadbackScratch.resize(resources.planetCellCount);
    const std::uint32_t tracerStateBytes = static_cast<std::uint32_t>(
        initialTracerStates.size() * sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState)
    );
    const std::uint32_t tracerEdgeFluxBytes =
        resources.planetEdgeCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereTracerEdgeFlux));
    const std::uint32_t tracerLimiterBytes =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereTracerLimiter));
    const SDL_GPUBufferUsageFlags storageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
        SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    const SDL_GPUBufferUsageFlags computeStorageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;

    resources.planetAtmosphereTracerEdgeFluxBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, tracerEdgeFluxBytes);
    resources.planetAtmosphereTracerLimiterBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, tracerLimiterBytes);
    resources.planetAtmosphereTracerStageBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, tracerStateBytes);

    bool allTracerStateBuffersCreated = true;
    for (std::uint32_t slotIndex = 0U; slotIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++slotIndex) {
        resources.planetAtmosphereTracerCellStateBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(storageUsage, initialTracerStates.data(), tracerStateBytes);
        allTracerStateBuffersCreated =
            allTracerStateBuffersCreated && (resources.planetAtmosphereTracerCellStateBuffers[slotIndex] != nullptr);
    }

    resources.activePlanetAtmosphereTracerBufferIndex = 0U;
    resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources.hasActiveAirborneOrPendingAtmosphereTracer =
        hasActiveAirborneOrPendingAtmosphereTracer(initialTracerStates);
    resources.preRecordHasActiveAirborneOrPendingAtmosphereTracer =
        resources.hasActiveAirborneOrPendingAtmosphereTracer;

    const SDL_GPUTransferBufferCreateInfo tracerUploadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, tracerStateBytes, 0U
    };
    const SDL_GPUTransferBufferCreateInfo tracerDownloadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, tracerStateBytes, 0U
    };
    resources.planetAtmosphereTracerUploadStagingBuffer =
        SDL_CreateGPUTransferBuffer(resources.gpuDevice, &tracerUploadInfo);
    resources.planetAtmosphereTracerDownloadBuffer =
        SDL_CreateGPUTransferBuffer(resources.gpuDevice, &tracerDownloadInfo);

    return allTracerStateBuffersCreated &&
           resources.planetAtmosphereTracerEdgeFluxBuffer != nullptr &&
           resources.planetAtmosphereTracerLimiterBuffer != nullptr &&
           resources.planetAtmosphereTracerStageBuffer != nullptr &&
           resources.planetAtmosphereTracerUploadStagingBuffer != nullptr &&
           resources.planetAtmosphereTracerDownloadBuffer != nullptr;
}

} // namespace derivean::render::simulation
