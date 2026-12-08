#include "gpu/fn/GpuResourceFactory.hpp"

#include "gpu/fn/BuildGpuMaterialTable.hpp"
#include "gpu/fn/BuildGpuPlanetAtmosphereBuffers.hpp"
#include "gpu/fn/BuildGpuPlanetBuffers.hpp"
#include "gpu/fn/BuildGpuPlanetDelaunayTopology.hpp"
#include "gpu/fn/BuildGpuPlanetGlobeVertices.hpp"
#include "gpu/fn/CreatePlanetAtmosphereTracerResources.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/type/GpuPlanetAtmosphereEdgeFlux.hpp"
#include "planet/fn/TransferAtmosphereWaveSpeedTelemetry.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionSchedule.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionState.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionStencil.hpp"
#include "world/fn/BuildOrbitalGlobeBounds.hpp"

#include <array>
#include <cstdio>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kEdgeFluxBytesPerEdge = 32U;
bool createSimulationPipelines(
    const device::GraphicsDevice& graphicsDevice,
    GpuSimulationResources& resources
) {
    resources.planetEdgeFluxPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetContinuumEdgeFlux.comp",
        .readOnlyStorageBufferCount = 2U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.planetCellUpdatePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetContinuumCellUpdate.comp",
        .readOnlyStorageBufferCount = 8U, .readWriteStorageBufferCount = 4U, .uniformBufferCount = 3U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.planetRadiativeJumpPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetRadiativeJump.comp",
        .readOnlyStorageBufferCount = 8U, .readWriteStorageBufferCount = 4U, .uniformBufferCount = 3U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.planetMantleDiffusionInitializePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetMantleDiffusionInitialize.comp",
        .readOnlyStorageBufferCount = 3U, .readWriteStorageBufferCount = 3U, .uniformBufferCount = 1U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.planetMantleDiffusionStepPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetMantleDiffusionStep.comp",
        .readOnlyStorageBufferCount = 4U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.planetAtmosphereEdgeFluxPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetAtmosphereEdgeFlux.comp",
        .readOnlyStorageBufferCount = 4U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 2U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.planetAtmosphereCellUpdatePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetAtmosphereCellUpdate.comp",
        .readOnlyStorageBufferCount = 6U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 2U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    return resources.planetEdgeFluxPipeline != nullptr &&
           resources.planetCellUpdatePipeline != nullptr &&
           resources.planetRadiativeJumpPipeline != nullptr &&
           resources.planetMantleDiffusionInitializePipeline != nullptr &&
           resources.planetMantleDiffusionStepPipeline != nullptr &&
           resources.planetAtmosphereEdgeFluxPipeline != nullptr &&
           resources.planetAtmosphereCellUpdatePipeline != nullptr;
}

} // namespace

bool initializeGpuSimulationResources(
    const device::GraphicsDevice& graphicsDevice,
    const engine::world::SimulationWorldState& worldState,
    GpuSimulationResources& resources
) {
    if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        releaseGpuSimulationResources(resources);
        return false;
    }
    resources.executionDispatchTrace = SimulationExecutionDispatchTrace{};
    resources.gpuDevice = graphicsDevice.deviceHandle();
    if (resources.gpuDevice == nullptr || !createSimulationPipelines(graphicsDevice, resources)) {
        releaseGpuSimulationResources(resources);
        return false;
    }

    const auto delaunayTopology = engine::gpu::buildGpuPlanetDelaunayTopology(worldState.planetGrid);
    if (delaunayTopology.empty()) {
        std::fprintf(stderr, "[render] Invalid GPU Delaunay topology.\n");
        releaseGpuSimulationResources(resources);
        return false;
    }
    resources.planetDelaunayTriangleCount = static_cast<std::uint32_t>(delaunayTopology.size());

    const auto materialTable = engine::gpu::buildGpuMaterialParametersTable(worldState.planetConfiguration);
    const auto edgeGeometry = engine::gpu::buildGpuPlanetEdgeGeometry(worldState.planetGrid);
    const auto cellTopology = engine::gpu::buildGpuPlanetCellTopology(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );
    const auto initialPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
    const auto initialMantleLayerStates =
        engine::gpu::buildGpuPlanetInitialMantleLayerStates(worldState.initialPlanetState);
    const auto initialAtmosphereStates =
        engine::gpu::buildGpuPlanetInitialAtmosphereCellStates(worldState.initialPlanetState);
    const auto globeVertices = engine::gpu::buildGpuPlanetGlobeVertices(worldState.planetGrid);
    const auto globeBounds = world::buildOrbitalGlobeBounds(worldState.planetGrid);
    resources.planetLaplacianSpectralBoundPerSquareMeter =
        computePlanetLaplacianSpectralBoundPerSquareMeter(worldState.planetGrid);
    const auto mantleDiffusionStencils = buildPlanetMantleDiffusionStencils(
        worldState.planetGrid, resources.planetLaplacianSpectralBoundPerSquareMeter
    );

    resources.planetCellCount = static_cast<std::uint32_t>(initialPlanetStates.size());
    resources.planetEdgeCount = static_cast<std::uint32_t>(edgeGeometry.size());
    resources.planetGlobeVertexCount = static_cast<std::uint32_t>(globeVertices.size());
    resources.orbitalGlobeBoundsCount = static_cast<std::uint32_t>(globeBounds.size());
    resources.planetMantleDiffusionChebyshevCache = PlanetMantleDiffusionChebyshevCache{};
    resources.planetReadbackScratch.resize(resources.planetCellCount);
    resources.planetMantleLayerReadbackScratch.resize(resources.planetCellCount);
    resources.planetAtmosphereReadbackScratch.resize(resources.planetCellCount);

    const std::uint32_t materialTableBytes = static_cast<std::uint32_t>(materialTable.size() * sizeof(engine::gpu::GpuMaterialParameters));
    const std::uint32_t edgeBytes = static_cast<std::uint32_t>(edgeGeometry.size() * sizeof(engine::gpu::GpuPlanetEdgeGeometry));
    const std::uint32_t topologyBytes = static_cast<std::uint32_t>(cellTopology.size() * sizeof(engine::gpu::GpuPlanetCellTopology));
    const std::uint32_t globeVertexBytes = static_cast<std::uint32_t>(globeVertices.size() * sizeof(engine::gpu::GpuPlanetGlobeVertex));
    const std::uint32_t planetStateBytes = static_cast<std::uint32_t>(initialPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerBytes = static_cast<std::uint32_t>(initialMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState));
    const std::uint32_t atmosphereStateBytes = static_cast<std::uint32_t>(initialAtmosphereStates.size() * sizeof(engine::gpu::GpuPlanetAtmosphereCellState));
    const std::uint32_t mantleDiffusionStencilBytes = static_cast<std::uint32_t>(mantleDiffusionStencils.size() * sizeof(PlanetMantleDiffusionStencil));
    const std::uint32_t mantleDiffusionStateBytes = resources.planetCellCount * static_cast<std::uint32_t>(sizeof(PlanetMantleDiffusionState));
    const std::uint32_t edgeFluxBytes = resources.planetEdgeCount * kEdgeFluxBytesPerEdge;
    const std::uint32_t atmosphereEdgeFluxBytes = resources.planetEdgeCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereEdgeFlux));
    const SDL_GPUBufferUsageFlags storageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    const SDL_GPUBufferUsageFlags computeStorageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;

    resources.materialTableBuffer = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        materialTable.data(),
        materialTableBytes
    );
    resources.planetEdgeBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, edgeGeometry.data(), edgeBytes);
    resources.planetTopologyBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, cellTopology.data(), topologyBytes);
    resources.planetDelaunayTopologyBuffer = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, delaunayTopology.data(),
        static_cast<std::uint32_t>(delaunayTopology.size() * sizeof(engine::gpu::GpuPlanetDelaunayTriangleTopology))
    );
    resources.planetGlobeVertexBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, globeVertices.data(), globeVertexBytes);
    resources.orbitalGlobeBoundsBuffer = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, globeBounds.data(),
        static_cast<std::uint32_t>(globeBounds.size() * sizeof(world::OrbitalGlobeBoundsNode))
    );
    resources.planetEdgeFluxBuffer = graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, edgeFluxBytes);
    resources.planetAtmosphereEdgeFluxBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, atmosphereEdgeFluxBytes);
    resources.planetAtmosphereStageBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, atmosphereStateBytes);
    for (std::uint32_t slotIndex = 0U; slotIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++slotIndex) {
        resources.planetCellStateBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(storageUsage, initialPlanetStates.data(), planetStateBytes);
        resources.planetMantleLayerBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(storageUsage, initialMantleLayerStates.data(), mantleLayerBytes);
        resources.planetAtmosphereCellStateBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(storageUsage, initialAtmosphereStates.data(), atmosphereStateBytes);
    }
    resources.planetMantleDiffusionStencilBuffer = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, mantleDiffusionStencils.data(), mantleDiffusionStencilBytes
    );
    resources.planetMantleDiffusionFirstTermBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, mantleDiffusionStateBytes);
    for (SDL_GPUBuffer*& termBuffer : resources.planetMantleDiffusionTermBuffers) {
        termBuffer = graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, mantleDiffusionStateBytes);
    }
    resources.planetMantleDiffusionAccumulationBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, mantleDiffusionStateBytes);
    resources.activePlanetBufferIndex = 0U;
    resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources.activePlanetAtmosphereBufferIndex = 0U;
    resources.protectedPreRecordPlanetAtmosphereBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    SDL_GPUTransferBufferCreateInfo planetUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, planetStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo mantleLayerUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, mantleLayerBytes, 0U};
    SDL_GPUTransferBufferCreateInfo atmosphereUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, atmosphereStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo planetDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, planetStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo mantleLayerDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, mantleLayerBytes, 0U};
    SDL_GPUTransferBufferCreateInfo atmosphereDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, atmosphereStateBytes, 0U};
    resources.planetUploadStagingBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &planetUploadInfo);
    resources.planetMantleLayerUploadStagingBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &mantleLayerUploadInfo);
    resources.planetAtmosphereUploadStagingBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &atmosphereUploadInfo);
    resources.planetDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &planetDownloadInfo);
    resources.planetMantleLayerDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &mantleLayerDownloadInfo);
    resources.planetAtmosphereDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &atmosphereDownloadInfo);
    bool allPlanetStateBuffersCreated = true;
    for (std::uint32_t slotIndex = 0U; slotIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++slotIndex) {
        allPlanetStateBuffersCreated =
            allPlanetStateBuffersCreated &&
            (resources.planetCellStateBuffers[slotIndex] != nullptr) &&
            (resources.planetMantleLayerBuffers[slotIndex] != nullptr) &&
            (resources.planetAtmosphereCellStateBuffers[slotIndex] != nullptr);
    }
    if (!initializeAtmosphereWaveSpeedTelemetryBuffers(graphicsDevice, resources) ||
        resources.materialTableBuffer == nullptr || resources.planetEdgeBuffer == nullptr ||
        resources.planetTopologyBuffer == nullptr || resources.planetDelaunayTopologyBuffer == nullptr ||
        resources.planetGlobeVertexBuffer == nullptr ||
        resources.orbitalGlobeBoundsBuffer == nullptr ||
        resources.planetEdgeFluxBuffer == nullptr || resources.planetAtmosphereEdgeFluxBuffer == nullptr ||
        resources.planetAtmosphereStageBuffer == nullptr ||
        !allPlanetStateBuffersCreated ||
        resources.planetMantleDiffusionStencilBuffer == nullptr ||
        resources.planetMantleDiffusionFirstTermBuffer == nullptr ||
        resources.planetMantleDiffusionTermBuffers[0] == nullptr ||
        resources.planetMantleDiffusionTermBuffers[1] == nullptr ||
        resources.planetMantleDiffusionTermBuffers[2] == nullptr ||
        resources.planetMantleDiffusionAccumulationBuffer == nullptr ||
        resources.planetUploadStagingBuffer == nullptr ||
        resources.planetMantleLayerUploadStagingBuffer == nullptr ||
        resources.planetAtmosphereUploadStagingBuffer == nullptr ||
        resources.planetDownloadBuffer == nullptr || resources.planetMantleLayerDownloadBuffer == nullptr ||
        resources.planetAtmosphereDownloadBuffer == nullptr) {
        std::fprintf(stderr, "[render] Failed to allocate GPU simulation buffers.\n");
        releaseGpuSimulationResources(resources);
        return false;
    }

    resources.preRecordObservedGpuPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
    initializeAtmosphereDynamicsSpeedBoundFromInitialState(resources, worldState);
    if (!createPlanetAtmosphereTracerResources(graphicsDevice, worldState, resources)) {
        std::fprintf(stderr, "[render] Failed to allocate GPU atmospheric tracer resources.\n");
        releaseGpuSimulationResources(resources);
        return false;
    }
    resources.pendingRetiredSubmissionFences.reserve(GpuSimulationResources::kMaximumInFlightRetiredSubmissionFences + 1U);
    return true;
}

} // namespace derivean::render::simulation
