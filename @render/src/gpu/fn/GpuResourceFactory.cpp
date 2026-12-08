// Cohesive GPU simulation compute pipeline acquisition and initial storage/uniform buffer factory (427 lines).
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"


#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuMaterialTable.hpp"
#include "gpu/fn/BuildGpuPlanetBuffers.hpp"
#include "gpu/fn/BuildGpuPlanetGlobeVertices.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "gpu/type/GpuHorizonSeamTriangle.hpp"
#include "material/type/RheologyModel.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionSchedule.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "surface/fn/InitializeSurfaceDomains.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionState.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionStencil.hpp"
#include "thermal/type/SurfaceAnchorInteriorColumn.hpp"
#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"
#include "world/fn/BuildOrbitalGlobeBounds.hpp"

#include <array>
#include <cstdio>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kEdgeFluxBytesPerEdge = 32U;
constexpr std::uint32_t kGroupsPerDomain = 64U * 64U;
// Surface shifts use the second block for the column, radiative and geothermal residuals of each workgroup.
constexpr std::uint32_t kGroupFluxScratchCapacityEntries = 2U * engine::gpu::gpuSurfaceDomainCount * kGroupsPerDomain;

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
        .readOnlyStorageBufferCount = 7U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
        .threadCountX = 64U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.planetRadiativeJumpPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/PlanetRadiativeJump.comp",
        .readOnlyStorageBufferCount = 6U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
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
    resources.surfaceInitializeDomainsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceInitializeDomains.comp",
        .readOnlyStorageBufferCount = 2U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 8U, .threadCountY = 8U, .threadCountZ = 1U,
    });
    resources.surfaceFluidStepPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceContinuumStep.comp",
        .readOnlyStorageBufferCount = 2U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 16U, .threadCountY = 16U, .threadCountZ = 1U,
    });
    resources.surfaceFluidStepDualPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceContinuumStepDual.comp",
        .readOnlyStorageBufferCount = 2U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 16U, .threadCountY = 16U, .threadCountZ = 1U,
    });
    resources.surfaceRadiativeJumpPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceRadiativeJump.comp",
        .readOnlyStorageBufferCount = 2U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 16U, .threadCountY = 16U, .threadCountZ = 1U,
    });
    resources.surfaceAnchorInteriorStepPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceAnchorInteriorStep.comp",
        .readOnlyStorageBufferCount = 1U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 1U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.surfaceFluidCouplePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceContinuumCouple.comp",
        .readOnlyStorageBufferCount = 1U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
        .threadCountX = 8U, .threadCountY = 8U, .threadCountZ = 1U,
    });
    resources.surfaceCouplingRefluxPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceCouplingReflux.comp",
        .readOnlyStorageBufferCount = 2U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
        .threadCountX = 256U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.surfaceFluidShiftPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceContinuumShift.comp",
        .readOnlyStorageBufferCount = 3U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
        .threadCountX = 8U, .threadCountY = 8U, .threadCountZ = 1U,
    });
    resources.surfaceApplyModificationPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceApplyModification.comp",
        .readOnlyStorageBufferCount = 1U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
        .threadCountX = 8U, .threadCountY = 8U, .threadCountZ = 1U,
    });
    resources.surfaceCompositePersistentSitePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceCompositePersistentSite.comp",
        .readOnlyStorageBufferCount = 2U, .readWriteStorageBufferCount = 2U, .uniformBufferCount = 1U,
        .threadCountX = 8U, .threadCountY = 8U, .threadCountZ = 1U,
    });
    resources.surfaceLedgerAccumulatePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceLedgerAccumulate.comp",
        .readOnlyStorageBufferCount = 1U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 256U, .threadCountY = 1U, .threadCountZ = 1U,
    });
    resources.surfaceProbePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/simulation/SurfaceProbe.comp",
        .readOnlyStorageBufferCount = 4U, .readWriteStorageBufferCount = 1U, .uniformBufferCount = 1U,
        .threadCountX = 8U, .threadCountY = 8U, .threadCountZ = 1U,
    });

    return resources.planetEdgeFluxPipeline != nullptr &&
           resources.planetCellUpdatePipeline != nullptr &&
           resources.planetRadiativeJumpPipeline != nullptr &&
           resources.planetMantleDiffusionInitializePipeline != nullptr &&
           resources.planetMantleDiffusionStepPipeline != nullptr &&
           resources.surfaceInitializeDomainsPipeline != nullptr &&
           resources.surfaceFluidStepPipeline != nullptr &&
           resources.surfaceFluidStepDualPipeline != nullptr &&
           resources.surfaceRadiativeJumpPipeline != nullptr &&
           resources.surfaceAnchorInteriorStepPipeline != nullptr &&
           resources.surfaceFluidCouplePipeline != nullptr &&
           resources.surfaceCouplingRefluxPipeline != nullptr &&
           resources.surfaceFluidShiftPipeline != nullptr &&
           resources.surfaceApplyModificationPipeline != nullptr &&
           resources.surfaceCompositePersistentSitePipeline != nullptr &&
           resources.surfaceLedgerAccumulatePipeline != nullptr &&
           resources.surfaceProbePipeline != nullptr;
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

    const auto materialTable = engine::gpu::buildGpuMaterialParametersTable(worldState.planetConfiguration);
    // Both surface render passes need only the rigid material bit from each uploaded table entry.
    // Keep the lookup in draw uniforms instead of rereading the full entry for every sampled vertex.
    static_assert(derivean::simulation::material::gpuMaterialTableSlotCount == 4U * 32U);
    constexpr float rigidSolidModel = static_cast<float>(derivean::simulation::material::RheologyModel::RigidSolid);
    resources.rigidSurfaceMaterialSlots = glm::uvec4{0U};
    for (std::uint32_t materialSlot = 0U; materialSlot < materialTable.size(); ++materialSlot) {
        if (materialTable[materialSlot].rheologyModelCode == rigidSolidModel) {
            resources.rigidSurfaceMaterialSlots[materialSlot / 32U] |= 1U << (materialSlot % 32U);
        }
    }
    const auto edgeGeometry = engine::gpu::buildGpuPlanetEdgeGeometry(worldState.planetGrid);
    const auto cellTopology = engine::gpu::buildGpuPlanetCellTopology(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );
    const auto initialPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
    const auto initialMantleLayerStates =
        engine::gpu::buildGpuPlanetInitialMantleLayerStates(worldState.initialPlanetState);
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

    const std::uint32_t materialTableBytes = static_cast<std::uint32_t>(materialTable.size() * sizeof(engine::gpu::GpuMaterialParameters));
    const std::uint32_t edgeBytes = static_cast<std::uint32_t>(edgeGeometry.size() * sizeof(engine::gpu::GpuPlanetEdgeGeometry));
    const std::uint32_t topologyBytes = static_cast<std::uint32_t>(cellTopology.size() * sizeof(engine::gpu::GpuPlanetCellTopology));
    const std::uint32_t globeVertexBytes = static_cast<std::uint32_t>(globeVertices.size() * sizeof(engine::gpu::GpuPlanetGlobeVertex));
    const std::uint32_t planetStateBytes = static_cast<std::uint32_t>(initialPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerBytes =
        static_cast<std::uint32_t>(initialMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState));
    const std::uint32_t mantleDiffusionStencilBytes =
        static_cast<std::uint32_t>(mantleDiffusionStencils.size() * sizeof(PlanetMantleDiffusionStencil));
    const std::uint32_t mantleDiffusionStateBytes =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(PlanetMantleDiffusionState));
    const std::uint32_t edgeFluxBytes = resources.planetEdgeCount * kEdgeFluxBytesPerEdge;
    const std::uint32_t surfaceStateBytes =
        engine::gpu::gpuSurfaceTotalCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t scratchBytes = kGroupFluxScratchCapacityEntries * 16U;
    const std::uint32_t ledgerBytes = engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));

    const SDL_GPUBufferUsageFlags storageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    const SDL_GPUBufferUsageFlags computeStorageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};

    resources.materialTableBuffer = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        materialTable.data(),
        materialTableBytes
    );
    resources.planetEdgeBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, edgeGeometry.data(), edgeBytes);
    resources.planetTopologyBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, cellTopology.data(), topologyBytes);
    resources.planetGlobeVertexBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, globeVertices.data(), globeVertexBytes);
    resources.orbitalGlobeBoundsBuffer = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, globeBounds.data(),
        static_cast<std::uint32_t>(globeBounds.size() * sizeof(world::OrbitalGlobeBoundsNode))
    );
    resources.planetEdgeFluxBuffer = graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, edgeFluxBytes);
    for (std::uint32_t slotIndex = 0U; slotIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++slotIndex) {
        resources.planetCellStateBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(storageUsage, initialPlanetStates.data(), planetStateBytes);
        resources.planetMantleLayerBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(storageUsage, initialMantleLayerStates.data(), mantleLayerBytes);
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
    for (std::uint32_t slotIndex = 0U; slotIndex < GpuSimulationResources::kSurfaceBufferSlotCount; ++slotIndex) {
        resources.surfaceCellStateBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(storageUsage, nullptr, surfaceStateBytes);
    }
    resources.groupFluxScratchBuffer = graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, nullptr, scratchBytes);
    const std::uint32_t surfacePlanetPatchBytes =
        engine::gpu::kMaxSurfacePlanetPatchTriangles *
        static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfacePlanetDelaunayTriangle));
    for (std::uint32_t slotIndex = 0U;
         slotIndex < GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
         ++slotIndex) {
        resources.domainBoundaryLedgerBuffers[slotIndex] =
            graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, zeroLedger.data(), ledgerBytes);
    }
    resources.domainBoundaryLedgerScratchBuffer =
        graphicsDevice.createInitializedStorageBuffer(computeStorageUsage, zeroLedger.data(), ledgerBytes);
    resources.probeOutputBuffer = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        nullptr,
        static_cast<std::uint32_t>(engine::gpu::kGpuSurfaceProbeGpuByteSize)
    );
    const std::uint32_t probeHorizonSeamPatchBytes =
        engine::gpu::kMaxHorizonSeamTriangles *
        static_cast<std::uint32_t>(sizeof(engine::gpu::GpuHorizonSeamTriangle));
    resources.surfacePlanetPatchBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, nullptr, surfacePlanetPatchBytes);
    resources.probeHorizonSeamPatchBuffer = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, nullptr, probeHorizonSeamPatchBytes);
    const SurfaceAnchorInteriorColumn initialInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
    const std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));
    for (std::uint32_t slotIndex = 0U;
         slotIndex < GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;
         ++slotIndex) {
        resources.surfaceAnchorInteriorBuffers[slotIndex] = graphicsDevice.createInitializedStorageBuffer(
            computeStorageUsage,
            &initialInteriorColumn,
            anchorInteriorBytes
        );
    }
    resources.activePlanetBufferIndex = 0U;
    resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources.activeSurfaceBufferIndex = 0U;
    resources.protectedPreRecordSurfaceBufferIndex = GpuSimulationResources::kSurfaceBufferSlotCount;
    resources.activeDomainBoundaryLedgerBufferIndex = 0U;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex =
        GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
    resources.activeSurfaceAnchorInteriorBufferIndex = 0U;
    resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex =
        GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;

    SDL_GPUTransferBufferCreateInfo planetUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, planetStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo mantleLayerUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, mantleLayerBytes, 0U};
    SDL_GPUTransferBufferCreateInfo surfaceUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, surfaceStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo ledgerUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, ledgerBytes, 0U};
    SDL_GPUTransferBufferCreateInfo surfacePlanetPatchUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, surfacePlanetPatchBytes, 0U};
    SDL_GPUTransferBufferCreateInfo probeHorizonSeamPatchUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, probeHorizonSeamPatchBytes, 0U};
    SDL_GPUTransferBufferCreateInfo anchorInteriorUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, anchorInteriorBytes, 0U};
    SDL_GPUTransferBufferCreateInfo probeDownloadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        static_cast<std::uint32_t>(engine::gpu::kGpuSurfaceProbeGpuByteSize),
        0U
    };
    SDL_GPUTransferBufferCreateInfo planetDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, planetStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo mantleLayerDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, mantleLayerBytes, 0U};
    SDL_GPUTransferBufferCreateInfo surfaceDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, surfaceStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo ledgerDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, ledgerBytes, 0U};
    SDL_GPUTransferBufferCreateInfo anchorInteriorDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, anchorInteriorBytes, 0U};

    resources.planetUploadStagingBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &planetUploadInfo);
    resources.planetMantleLayerUploadStagingBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &mantleLayerUploadInfo);
    resources.surfaceUploadStagingBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &surfaceUploadInfo);
    resources.ledgerUploadStagingBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &ledgerUploadInfo);
    resources.surfacePlanetPatchUploadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &surfacePlanetPatchUploadInfo);
    resources.probeHorizonSeamPatchUploadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &probeHorizonSeamPatchUploadInfo);
    resources.surfaceAnchorInteriorUploadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &anchorInteriorUploadInfo);
    resources.probeHorizonSeamPatchCache = {};
    for (std::size_t slot = 0U; slot < GpuSimulationResources::kProbeRingSlotCount; ++slot) {
        resources.probeDownloadBuffers[slot] = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &probeDownloadInfo);
    }
    resources.planetDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &planetDownloadInfo);
    resources.planetMantleLayerDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &mantleLayerDownloadInfo);
    resources.surfaceDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &surfaceDownloadInfo);
    resources.ledgerDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &ledgerDownloadInfo);
    resources.surfaceAnchorInteriorDownloadBuffer = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &anchorInteriorDownloadInfo);

    bool allProbeBuffersCreated = true;
    for (SDL_GPUTransferBuffer* probeBuffer : resources.probeDownloadBuffers) {
        allProbeBuffersCreated = allProbeBuffersCreated && (probeBuffer != nullptr);
    }
    bool allPlanetStateBuffersCreated = true;
    for (std::uint32_t slotIndex = 0U; slotIndex < GpuSimulationResources::kPlanetBufferSlotCount; ++slotIndex) {
        allPlanetStateBuffersCreated =
            allPlanetStateBuffersCreated &&
            (resources.planetCellStateBuffers[slotIndex] != nullptr) &&
            (resources.planetMantleLayerBuffers[slotIndex] != nullptr);
    }
    bool allSurfaceStateBuffersCreated = true;
    for (SDL_GPUBuffer* surfaceCellBuffer : resources.surfaceCellStateBuffers) {
        allSurfaceStateBuffersCreated = allSurfaceStateBuffersCreated && (surfaceCellBuffer != nullptr);
    }
    bool allDomainBoundaryLedgerBuffersCreated = true;
    for (SDL_GPUBuffer* ledgerBuffer : resources.domainBoundaryLedgerBuffers) {
        allDomainBoundaryLedgerBuffersCreated = allDomainBoundaryLedgerBuffersCreated && (ledgerBuffer != nullptr);
    }
    bool allAnchorInteriorBuffersCreated = true;
    for (SDL_GPUBuffer* anchorInteriorBuffer : resources.surfaceAnchorInteriorBuffers) {
        allAnchorInteriorBuffersCreated = allAnchorInteriorBuffersCreated && (anchorInteriorBuffer != nullptr);
    }
    if (resources.materialTableBuffer == nullptr || resources.planetEdgeBuffer == nullptr ||
        resources.planetTopologyBuffer == nullptr || resources.planetGlobeVertexBuffer == nullptr ||
        resources.orbitalGlobeBoundsBuffer == nullptr ||
        resources.planetEdgeFluxBuffer == nullptr || !allPlanetStateBuffersCreated ||
        resources.planetMantleDiffusionStencilBuffer == nullptr ||
        resources.planetMantleDiffusionFirstTermBuffer == nullptr ||
        resources.planetMantleDiffusionTermBuffers[0] == nullptr ||
        resources.planetMantleDiffusionTermBuffers[1] == nullptr ||
        resources.planetMantleDiffusionTermBuffers[2] == nullptr ||
        resources.planetMantleDiffusionAccumulationBuffer == nullptr ||
        !allSurfaceStateBuffersCreated ||
        resources.groupFluxScratchBuffer == nullptr ||
        !allDomainBoundaryLedgerBuffersCreated ||
        resources.domainBoundaryLedgerScratchBuffer == nullptr ||
        resources.probeOutputBuffer == nullptr ||
        resources.surfacePlanetPatchBuffer == nullptr || resources.probeHorizonSeamPatchBuffer == nullptr ||
        !allAnchorInteriorBuffersCreated ||
        resources.planetUploadStagingBuffer == nullptr ||
        resources.planetMantleLayerUploadStagingBuffer == nullptr || resources.surfaceUploadStagingBuffer == nullptr ||
        resources.ledgerUploadStagingBuffer == nullptr || resources.surfacePlanetPatchUploadBuffer == nullptr ||
        resources.probeHorizonSeamPatchUploadBuffer == nullptr ||
        resources.surfaceAnchorInteriorUploadBuffer == nullptr ||
        !allProbeBuffersCreated ||
        resources.planetDownloadBuffer == nullptr || resources.planetMantleLayerDownloadBuffer == nullptr ||
        resources.surfaceDownloadBuffer == nullptr || resources.ledgerDownloadBuffer == nullptr ||
        resources.surfaceAnchorInteriorDownloadBuffer == nullptr) {
        std::fprintf(stderr, "[render] Failed to allocate GPU simulation buffers.\n");
        releaseGpuSimulationResources(resources);
        return false;
    }

    resources.domainShiftRemainderEastMeters.fill(0.0);
    resources.domainShiftRemainderNorthMeters.fill(0.0);
    resources.pendingRetiredSubmissionFences.reserve(
        GpuSimulationResources::kMaximumInFlightRetiredSubmissionFences + 1U
    );

    // Initialize all 1,048,576 surface cells directly on GPU via SurfaceInitializeDomains.comp with the shared phase
    // equilibrium and authoritative base-surface rules (zero CPU surface physics or 64 MB startup upload, #112).
    const auto initialAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch initialSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor
    );
    if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
            resources,
            worldState.planetConfiguration,
            initialAnchorSample.specificEnthalpyEquivalentKelvin,
            worldState.currentPlanetState.primaryFluidMaterial,
            worldState.surfaceAnchor,
            worldState.elapsedSimulationSeconds,
            initialAnchorSample.fluidDepthMeters,
            initialSpatialPatch.hasSpatialSamples ? &initialSpatialPatch : nullptr,
            initialInteriorColumn,
            true
        )) {
        std::fprintf(stderr, "[render] Failed to initialize GPU surface domains.\n");
        releaseGpuSimulationResources(resources);
        return false;
    }
    return true;
}

} // namespace derivean::render::simulation
