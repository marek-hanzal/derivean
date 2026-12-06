// Cohesive GPU Compute orchestrator for SCVT planet, 4-domain surface physics, radiative jumps, accounting ledger, and persistence (1175 lines).
#include "simulation/service/GpuSimulationEngine.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "simulation/type/PlanetCellUpdateUniforms.hpp"
#include "simulation/type/PlanetEdgeFluxUniforms.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"
#include "simulation/type/SurfaceCouplingUniforms.hpp"
#include "simulation/type/SurfaceLedgerAccumulateUniforms.hpp"
#include "simulation/type/SurfaceProbeUniforms.hpp"
#include "simulation/type/SurfaceShiftUniforms.hpp"
#include "simulation/type/SurfaceStepUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kEdgeFluxBytesPerEdge = 32U;
constexpr std::uint32_t kGroupsPerDomain = 64U * 64U;
constexpr std::uint32_t kGroupFluxScratchCapacityEntries = engine::gpu::gpuSurfaceDomainCount * kGroupsPerDomain;
constexpr std::size_t kMaximumCachedSurfaceRegions = 4U;
constexpr std::size_t kReplayStepsPerCommandBuffer = 64U;

void releaseBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& bufferHandle) noexcept {
    if (bufferHandle != nullptr) {
        SDL_ReleaseGPUBuffer(device, bufferHandle);
        bufferHandle = nullptr;
    }
}

void releaseTransferIfValid(SDL_GPUDevice* device, SDL_GPUTransferBuffer*& transferHandle) noexcept {
    if (transferHandle != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferHandle);
        transferHandle = nullptr;
    }
}

void releasePipelineIfValid(SDL_GPUDevice* device, SDL_GPUComputePipeline*& pipelineHandle) noexcept {
    if (pipelineHandle != nullptr) {
        SDL_ReleaseGPUComputePipeline(device, pipelineHandle);
        pipelineHandle = nullptr;
    }
}

double computeGreatCircleDistanceMeters(
    const derivean::simulation::math::Vector3Double& firstDirection,
    const derivean::simulation::math::Vector3Double& secondDirection,
    double planetRadiusMeters
) noexcept {
    const double cosineAngle = std::clamp(
        derivean::simulation::math::computeDotProduct(firstDirection, secondDirection),
        -1.0,
        1.0
    );
    return std::acos(cosineAngle) * planetRadiusMeters;
}

} // namespace

GpuSimulationEngine::~GpuSimulationEngine() {
    shutdown();
}

bool GpuSimulationEngine::initialize(
    const device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& worldState
) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    if (gpuDevice_ == nullptr) {
        return false;
    }

    planetEdgeFluxPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/PlanetContinuumEdgeFlux.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    planetCellUpdatePipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/PlanetContinuumCellUpdate.comp",
        .readOnlyStorageBufferCount = 5U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    planetRadiativeJumpPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/PlanetRadiativeJump.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    surfaceFluidStepPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceContinuumStep.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    surfaceRadiativeJumpPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceRadiativeJump.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    surfaceFluidCouplePipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceContinuumCouple.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    surfaceFluidShiftPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceContinuumShift.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    surfaceLedgerAccumulatePipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceLedgerAccumulate.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 256U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    surfaceProbePipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceProbe.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 1U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });

    if (planetEdgeFluxPipeline_ == nullptr || planetCellUpdatePipeline_ == nullptr ||
        planetRadiativeJumpPipeline_ == nullptr || surfaceFluidStepPipeline_ == nullptr ||
        surfaceRadiativeJumpPipeline_ == nullptr || surfaceFluidCouplePipeline_ == nullptr ||
        surfaceFluidShiftPipeline_ == nullptr || surfaceLedgerAccumulatePipeline_ == nullptr ||
        surfaceProbePipeline_ == nullptr) {
        shutdown();
        return false;
    }

    const auto materialTable = engine::gpu::buildGpuMaterialParametersTable();
    const auto edgeGeometry = engine::gpu::buildGpuPlanetEdgeGeometry(worldState.planetGrid);
    const auto cellTopology = engine::gpu::buildGpuPlanetCellTopology(worldState.planetGrid, worldState.planetConfiguration);
    const auto initialPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
    const auto globeVertices = engine::gpu::buildGpuPlanetGlobeVertices(worldState.planetGrid);
    const auto initialSurfaceStates = engine::gpu::buildGpuInitialSurfaceDomains(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor,
        worldState.elapsedSimulationSeconds,
        *worldState.performanceThreadPool
    );

    planetCellCount_ = static_cast<std::uint32_t>(initialPlanetStates.size());
    planetEdgeCount_ = static_cast<std::uint32_t>(edgeGeometry.size());
    planetGlobeVertexCount_ = static_cast<std::uint32_t>(globeVertices.size());
    planetReadbackScratch_.resize(planetCellCount_);

    const std::uint32_t materialTableBytes =
        static_cast<std::uint32_t>(materialTable.size() * sizeof(engine::gpu::GpuMaterialParameters));
    const std::uint32_t edgeBytes = static_cast<std::uint32_t>(edgeGeometry.size() * sizeof(engine::gpu::GpuPlanetEdgeGeometry));
    const std::uint32_t topologyBytes = static_cast<std::uint32_t>(cellTopology.size() * sizeof(engine::gpu::GpuPlanetCellTopology));
    const std::uint32_t globeVertexBytes = static_cast<std::uint32_t>(globeVertices.size() * sizeof(engine::gpu::GpuPlanetGlobeVertex));
    const std::uint32_t planetStateBytes = static_cast<std::uint32_t>(initialPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t edgeFluxBytes = planetEdgeCount_ * kEdgeFluxBytesPerEdge;
    const std::uint32_t surfaceStateBytes = static_cast<std::uint32_t>(initialSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState));
    const std::uint32_t scratchBytes = kGroupFluxScratchCapacityEntries * 16U;
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));

    const SDL_GPUBufferUsageFlags storageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};

    materialTableBuffer_ = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        materialTable.data(),
        materialTableBytes
    );
    planetEdgeBuffer_ = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, edgeGeometry.data(), edgeBytes);
    planetTopologyBuffer_ = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, cellTopology.data(), topologyBytes);
    planetGlobeVertexBuffer_ = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, globeVertices.data(), globeVertexBytes);
    planetEdgeFluxBuffer_ = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        nullptr,
        edgeFluxBytes
    );
    planetCellStateBuffers_[0] = graphicsDevice.createInitializedStorageBuffer(storageUsage, initialPlanetStates.data(), planetStateBytes);
    planetCellStateBuffers_[1] = graphicsDevice.createInitializedStorageBuffer(storageUsage, initialPlanetStates.data(), planetStateBytes);
    surfaceCellStateBuffers_[0] = graphicsDevice.createInitializedStorageBuffer(storageUsage, initialSurfaceStates.data(), surfaceStateBytes);
    surfaceCellStateBuffers_[1] = graphicsDevice.createInitializedStorageBuffer(storageUsage, initialSurfaceStates.data(), surfaceStateBytes);
    groupFluxScratchBuffer_ = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        nullptr,
        scratchBytes
    );
    domainBoundaryLedgerBuffer_ = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        zeroLedger.data(),
        ledgerBytes
    );
    probeOutputBuffer_ = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        nullptr,
        static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceProbeResult))
    );

    SDL_GPUTransferBufferCreateInfo planetUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, planetStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo surfaceUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, surfaceStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo ledgerUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, ledgerBytes, 0U};
    SDL_GPUTransferBufferCreateInfo probeDownloadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceProbeResult)),
        0U
    };
    SDL_GPUTransferBufferCreateInfo planetDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, planetStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo surfaceDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, surfaceStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo ledgerDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, ledgerBytes, 0U};

    planetUploadStagingBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &planetUploadInfo);
    surfaceUploadStagingBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &surfaceUploadInfo);
    ledgerUploadStagingBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &ledgerUploadInfo);
    probeDownloadBuffers_[0] = SDL_CreateGPUTransferBuffer(gpuDevice_, &probeDownloadInfo);
    probeDownloadBuffers_[1] = SDL_CreateGPUTransferBuffer(gpuDevice_, &probeDownloadInfo);
    planetDownloadBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &planetDownloadInfo);
    surfaceDownloadBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &surfaceDownloadInfo);
    ledgerDownloadBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &ledgerDownloadInfo);

    if (materialTableBuffer_ == nullptr || planetEdgeBuffer_ == nullptr || planetTopologyBuffer_ == nullptr ||
        planetGlobeVertexBuffer_ == nullptr || planetEdgeFluxBuffer_ == nullptr ||
        planetCellStateBuffers_[0] == nullptr || planetCellStateBuffers_[1] == nullptr ||
        surfaceCellStateBuffers_[0] == nullptr || surfaceCellStateBuffers_[1] == nullptr ||
        groupFluxScratchBuffer_ == nullptr || domainBoundaryLedgerBuffer_ == nullptr ||
        probeOutputBuffer_ == nullptr || planetUploadStagingBuffer_ == nullptr ||
        surfaceUploadStagingBuffer_ == nullptr || ledgerUploadStagingBuffer_ == nullptr ||
        probeDownloadBuffers_[0] == nullptr || probeDownloadBuffers_[1] == nullptr ||
        planetDownloadBuffer_ == nullptr || surfaceDownloadBuffer_ == nullptr || ledgerDownloadBuffer_ == nullptr) {
        std::fprintf(stderr, "[render] Failed to allocate GPU simulation buffers.\n");
        shutdown();
        return false;
    }

    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    committedSimulationEvents_.clear();
    accumulatedSurfaceRadiationSeconds_ = 0.0;
    surfaceRegionCache_.clear();
    domainShiftRemainderEastMeters_.fill(0.0);
    domainShiftRemainderNorthMeters_.fill(0.0);
    return true;
}

void GpuSimulationEngine::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    if (pendingReadbackFence_ != nullptr) {
        SDL_ReleaseGPUFence(gpuDevice_, pendingReadbackFence_);
        pendingReadbackFence_ = nullptr;
        pendingReadbackIncludesPlanetSnapshot_ = false;
    }
    releasePipelineIfValid(gpuDevice_, planetEdgeFluxPipeline_);
    releasePipelineIfValid(gpuDevice_, planetCellUpdatePipeline_);
    releasePipelineIfValid(gpuDevice_, planetRadiativeJumpPipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceFluidStepPipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceRadiativeJumpPipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceFluidCouplePipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceFluidShiftPipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceLedgerAccumulatePipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceProbePipeline_);

    releaseBufferIfValid(gpuDevice_, materialTableBuffer_);
    releaseBufferIfValid(gpuDevice_, planetEdgeBuffer_);
    releaseBufferIfValid(gpuDevice_, planetTopologyBuffer_);
    releaseBufferIfValid(gpuDevice_, planetGlobeVertexBuffer_);
    releaseBufferIfValid(gpuDevice_, planetEdgeFluxBuffer_);
    releaseBufferIfValid(gpuDevice_, planetCellStateBuffers_[0]);
    releaseBufferIfValid(gpuDevice_, planetCellStateBuffers_[1]);
    releaseBufferIfValid(gpuDevice_, surfaceCellStateBuffers_[0]);
    releaseBufferIfValid(gpuDevice_, surfaceCellStateBuffers_[1]);
    releaseBufferIfValid(gpuDevice_, groupFluxScratchBuffer_);
    releaseBufferIfValid(gpuDevice_, domainBoundaryLedgerBuffer_);
    releaseBufferIfValid(gpuDevice_, probeOutputBuffer_);

    releaseTransferIfValid(gpuDevice_, planetUploadStagingBuffer_);
    releaseTransferIfValid(gpuDevice_, surfaceUploadStagingBuffer_);
    releaseTransferIfValid(gpuDevice_, ledgerUploadStagingBuffer_);
    releaseTransferIfValid(gpuDevice_, probeDownloadBuffers_[0]);
    releaseTransferIfValid(gpuDevice_, probeDownloadBuffers_[1]);
    releaseTransferIfValid(gpuDevice_, planetDownloadBuffer_);
    releaseTransferIfValid(gpuDevice_, surfaceDownloadBuffer_);
    releaseTransferIfValid(gpuDevice_, ledgerDownloadBuffer_);

    committedSimulationEvents_.clear();
    accumulatedSurfaceRadiationSeconds_ = 0.0;
    surfaceRegionCache_.clear();
    gpuDevice_ = nullptr;
}

void GpuSimulationEngine::uploadBufferWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount
) const {
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, uploadStagingBuffer, true);
    if (mappedPointer == nullptr) {
        return;
    }
    std::memcpy(mappedPointer, sourceDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, uploadStagingBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUTransferBufferLocation transferSource{uploadStagingBuffer, 0U};
    SDL_GPUBufferRegion bufferDestination{destinationBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &transferSource, &bufferDestination, true);
    SDL_EndGPUCopyPass(copyPass);
}

void GpuSimulationEngine::dispatchLedgerAccumulation(
    SDL_GPUCommandBuffer* commandBuffer,
    std::uint32_t targetDomainIndex,
    std::uint32_t scratchStartOffset,
    std::uint32_t scratchEntryCount
) const {
    SDL_GPUStorageBufferReadWriteBinding ledgerBinding{domainBoundaryLedgerBuffer_, false};
    SDL_GPUComputePass* accumulatePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &ledgerBinding, 1U);
    SDL_BindGPUComputePipeline(accumulatePass, surfaceLedgerAccumulatePipeline_);
    SDL_GPUBuffer* scratchInput = groupFluxScratchBuffer_;
    SDL_BindGPUComputeStorageBuffers(accumulatePass, 0U, &scratchInput, 1U);

    SurfaceLedgerAccumulateUniforms accumulateUniforms{};
    accumulateUniforms.targetDomainIndex = targetDomainIndex;
    accumulateUniforms.scratchStartOffset = scratchStartOffset;
    accumulateUniforms.scratchEntryCount = scratchEntryCount;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &accumulateUniforms, sizeof(accumulateUniforms));
    SDL_DispatchGPUCompute(accumulatePass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(accumulatePass);
}

void GpuSimulationEngine::dispatchSurfaceCouplingPair(
    SDL_GPUCommandBuffer* commandBuffer,
    std::uint32_t fineDomainIndex,
    std::uint32_t coarseDomainIndex,
    std::uint32_t couplingDirection
) const {
    const std::uint32_t targetDomainIndex = (couplingDirection == 0U) ? fineDomainIndex : coarseDomainIndex;
    constexpr std::uint32_t kHaloPerimeterGroupCount = 496U; // 64^2 - 60^2 border 8x8 tiles (8.25x fewer than full grid)
    const std::uint32_t dispatchGroupsX = (couplingDirection == 0U) ? kHaloPerimeterGroupCount : 8U;
    const std::uint32_t dispatchGroupsY = (couplingDirection == 0U) ? 1U : 8U;
    const float targetSpacing = engine::gpu::gpuSurfaceDomainSpacingMeters[targetDomainIndex];

    SDL_GPUStorageBufferReadWriteBinding rwBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{surfaceCellStateBuffers_[activeSurfaceBufferIndex_], false},
        SDL_GPUStorageBufferReadWriteBinding{groupFluxScratchBuffer_, false},
    };
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, rwBindings, 2U);
    SDL_BindGPUComputePipeline(pass, surfaceFluidCouplePipeline_);

    SurfaceCouplingUniforms uniforms{};
    uniforms.fineDomainIndex = fineDomainIndex;
    uniforms.coarseDomainIndex = coarseDomainIndex;
    uniforms.couplingDirection = couplingDirection;
    uniforms.dispatchGroupCountX = dispatchGroupsX;
    uniforms.fineReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[fineDomainIndex];
    uniforms.coarseReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[coarseDomainIndex];
    uniforms.boundaryBlendWeight = 0.45f;
    uniforms.restrictionBlendWeight = 0.35f;
    uniforms.targetDomainCellAreaSquareMeters = targetSpacing * targetSpacing;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DispatchGPUCompute(pass, dispatchGroupsX, dispatchGroupsY, 1U);
    SDL_EndGPUComputePass(pass);

    dispatchLedgerAccumulation(commandBuffer, targetDomainIndex, 0U, dispatchGroupsX * dispatchGroupsY);
}

void GpuSimulationEngine::dispatchTwoWaySurfaceCoupling(SDL_GPUCommandBuffer* commandBuffer) const {
    for (std::uint32_t offset = engine::gpu::gpuSurfaceDomainCount - 1U; offset > 0U; --offset) {
        dispatchSurfaceCouplingPair(commandBuffer, offset - 1U, offset, 0U);
    }
    for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
        dispatchSurfaceCouplingPair(commandBuffer, fineDomain, fineDomain + 1U, 1U);
    }
}

void GpuSimulationEngine::dispatchSurfacePhysicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    const engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) {
    if (stepDeltaSeconds <= 0.0) {
        return;
    }

    std::uint32_t domainZeroSubsteps =
        std::clamp(static_cast<std::uint32_t>(std::ceil(stepDeltaSeconds / 0.0048)), 1U, 11U);
    if ((domainZeroSubsteps & 1U) == 0U) {
        domainZeroSubsteps += 1U;
    }
    const float domainZeroDeltaSeconds =
        static_cast<float>(stepDeltaSeconds / static_cast<double>(domainZeroSubsteps));
    const float coarseDomainDeltaSeconds = static_cast<float>(stepDeltaSeconds);

    SurfaceStepUniforms stepUniforms{};
    stepUniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    stepUniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };
    stepUniforms.domainStepDeltaSeconds = glm::vec4{
        domainZeroDeltaSeconds,
        coarseDomainDeltaSeconds,
        coarseDomainDeltaSeconds,
        coarseDomainDeltaSeconds,
    };
    stepUniforms.physicsParameters = glm::vec4{
        static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared),
        static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient),
        0.0f,
        0.0f,
    };

    for (std::uint32_t substepIndex = 0U; substepIndex < domainZeroSubsteps; ++substepIndex) {
        const std::uint32_t nextSurfaceIndex = 1U - activeSurfaceBufferIndex_;
        const std::uint32_t dispatchDomainCount =
            (substepIndex == 0U) ? engine::gpu::gpuSurfaceDomainCount : 1U;
        SDL_GPUStorageBufferReadWriteBinding outputBinding{surfaceCellStateBuffers_[nextSurfaceIndex], false};
        SDL_GPUComputePass* stepPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
        SDL_BindGPUComputePipeline(stepPass, surfaceFluidStepPipeline_);
        SDL_GPUBuffer* readOnlyBuffers[2] = {
            surfaceCellStateBuffers_[activeSurfaceBufferIndex_],
            materialTableBuffer_,
        };
        SDL_BindGPUComputeStorageBuffers(stepPass, 0U, readOnlyBuffers, 2U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(stepPass, 64U, 64U, dispatchDomainCount);
        SDL_EndGPUComputePass(stepPass);
        activeSurfaceBufferIndex_ = nextSurfaceIndex;
    }

    dispatchTwoWaySurfaceCoupling(commandBuffer);
}

void GpuSimulationEngine::dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    const engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) const {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0 ||
        !worldState.planetConfiguration.enableRadiativeCoolingToSpace) {
        return;
    }
    SDL_GPUStorageBufferReadWriteBinding planetBinding{planetCellStateBuffers_[activePlanetBufferIndex_], false};
    SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &planetBinding, 1U);
    SDL_BindGPUComputePipeline(jumpPass, planetRadiativeJumpPipeline_);
    SDL_GPUBuffer* materialBuffer = materialTableBuffer_;
    SDL_BindGPUComputeStorageBuffers(jumpPass, 0U, &materialBuffer, 1U);

    RadiativeJumpUniforms jumpUniforms{};
    jumpUniforms.elementCount = planetCellCount_;
    jumpUniforms.jumpDeltaSeconds = static_cast<float>(jumpDeltaSeconds);
    jumpUniforms.spaceBackgroundTemperatureKelvin =
        static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
    jumpUniforms.thermalMixedLayerReferenceDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
    SDL_DispatchGPUCompute(jumpPass, (planetCellCount_ + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(jumpPass);
}

void GpuSimulationEngine::dispatchSurfaceRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    const engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) const {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0 ||
        !worldState.planetConfiguration.enableRadiativeCoolingToSpace) {
        return;
    }
    SDL_GPUStorageBufferReadWriteBinding surfaceBinding{surfaceCellStateBuffers_[activeSurfaceBufferIndex_], false};
    SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &surfaceBinding, 1U);
    SDL_BindGPUComputePipeline(jumpPass, surfaceRadiativeJumpPipeline_);
    SDL_GPUBuffer* materialBuffer = materialTableBuffer_;
    SDL_BindGPUComputeStorageBuffers(jumpPass, 0U, &materialBuffer, 1U);

    RadiativeJumpUniforms jumpUniforms{};
    jumpUniforms.elementCount = engine::gpu::gpuSurfaceTotalCellCount;
    jumpUniforms.jumpDeltaSeconds = static_cast<float>(jumpDeltaSeconds);
    jumpUniforms.spaceBackgroundTemperatureKelvin =
        static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
    jumpUniforms.thermalMixedLayerReferenceDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
    SDL_DispatchGPUCompute(jumpPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
    SDL_EndGPUComputePass(jumpPass);
}

void GpuSimulationEngine::dispatchRadiativeTimeJump(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0) {
        return;
    }
    worldState.elapsedSimulationSeconds += jumpDeltaSeconds;
    worldState.completedSimulationSteps += 1ULL;
    committedSimulationEvents_.push_back(CommittedSimulationEvent{jumpDeltaSeconds, true});

    dispatchPlanetRadiativeCoolingPass(commandBuffer, worldState, jumpDeltaSeconds);
    dispatchSurfaceRadiativeCoolingPass(commandBuffer, worldState, jumpDeltaSeconds);
}

bool GpuSimulationEngine::downloadActiveSurfaceStates(
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates
) const {
    if (gpuDevice_ == nullptr || surfaceDownloadBuffer_ == nullptr) {
        return false;
    }
    const std::uint32_t surfaceBytes =
        engine::gpu::gpuSurfaceTotalCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUBufferRegion source{surfaceCellStateBuffers_[activeSurfaceBufferIndex_], 0U, surfaceBytes};
    SDL_GPUTransferBufferLocation destination{surfaceDownloadBuffer_, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice_, fence);
    } else {
        SDL_WaitForGPUIdle(gpuDevice_);
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, surfaceDownloadBuffer_, false);
    if (mappedPointer == nullptr) {
        return false;
    }
    outStates.resize(engine::gpu::gpuSurfaceTotalCellCount);
    std::memcpy(outStates.data(), mappedPointer, surfaceBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, surfaceDownloadBuffer_);
    return true;
}

bool GpuSimulationEngine::uploadSurfaceStatesBlocking(
    std::span<const engine::gpu::GpuSurfaceCellState> states
) {
    if (gpuDevice_ == nullptr || states.size() != engine::gpu::gpuSurfaceTotalCellCount) {
        return false;
    }
    const std::uint32_t surfaceBytes =
        static_cast<std::uint32_t>(states.size() * sizeof(engine::gpu::GpuSurfaceCellState));
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    uploadBufferWithinCommandBuffer(
        commandBuffer,
        surfaceCellStateBuffers_[activeSurfaceBufferIndex_],
        surfaceUploadStagingBuffer_,
        states.data(),
        surfaceBytes
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice_, fence);
    }
    return true;
}

bool GpuSimulationEngine::downloadSurfaceBoundaryLedger(
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
) const {
    if (gpuDevice_ == nullptr || ledgerDownloadBuffer_ == nullptr) {
        return false;
    }
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUBufferRegion source{domainBoundaryLedgerBuffer_, 0U, ledgerBytes};
    SDL_GPUTransferBufferLocation destination{ledgerDownloadBuffer_, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice_, fence);
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, ledgerDownloadBuffer_, false);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(outLedger.data(), mappedPointer, ledgerBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, ledgerDownloadBuffer_);
    return true;
}

bool GpuSimulationEngine::uploadSurfaceBoundaryLedgerBlocking(
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
) {
    if (gpuDevice_ == nullptr || ledgerUploadStagingBuffer_ == nullptr) {
        return false;
    }
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    uploadBufferWithinCommandBuffer(
        commandBuffer,
        domainBoundaryLedgerBuffer_,
        ledgerUploadStagingBuffer_,
        ledger.data(),
        ledgerBytes
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice_, fence);
    }
    return true;
}

void GpuSimulationEngine::applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot
) const {
    const std::size_t cellCount = std::min<std::size_t>(snapshot.size(), worldState.planetGrid.totalCellCount);
    auto& livePlanet = worldState.currentPlanetState;
    livePlanet.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
    livePlanet.completedStepCount = worldState.completedSimulationSteps;
    if (livePlanet.cumulativeRadiatedDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeRadiatedDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const engine::gpu::GpuPlanetCellState& gpuState = snapshot[cellIndex];
        livePlanet.fluidDepthMeters[cellIndex] = static_cast<double>(gpuState.fluidDepthMeters);
        livePlanet.bedrockElevationMeters[cellIndex] = static_cast<double>(gpuState.bedrockElevationMeters);
        livePlanet.momentumComponentX[cellIndex] = static_cast<double>(gpuState.momentumComponentX);
        livePlanet.momentumComponentY[cellIndex] = static_cast<double>(gpuState.momentumComponentY);
        livePlanet.momentumComponentZ[cellIndex] = static_cast<double>(gpuState.momentumComponentZ);
        livePlanet.depthTemperatureProduct[cellIndex] = static_cast<double>(gpuState.depthTemperatureProduct);
        livePlanet.temperatureKelvin[cellIndex] = static_cast<double>(gpuState.temperatureKelvin);
        livePlanet.depthRateMetersPerSecond[cellIndex] = static_cast<double>(gpuState.depthRateMetersPerSecond);
        livePlanet.temperatureRateKelvinPerSecond[cellIndex] = static_cast<double>(gpuState.temperatureRateKelvinPerSecond);
        livePlanet.cumulativeRadiatedDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeRadiatedDepthTemperature);
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.outgoingLongwaveFluxWattsPerSquareMeter);
    }
    worldState.lastSyncedPlanetTimeSeconds = worldState.elapsedSimulationSeconds;
    worldState.latestPlanetDiagnostics = computeGpuPlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        snapshot,
        worldState.initialPlanetState.initialTotalFluidMassKilograms,
        worldState.initialPlanetState.initialTotalThermalEnergyJoules,
        worldState.elapsedSimulationSeconds,
        worldState.completedSimulationSteps,
        lastPlanetStepDeltaSeconds_,
        worldState.efficiencyThreadPool.get()
    );
    livePlanet.cumulativeRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    livePlanet.lastInstantaneousRadiatedPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiatedPowerWatts;
}

bool GpuSimulationEngine::syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState) {
    if (gpuDevice_ == nullptr || planetDownloadBuffer_ == nullptr) {
        return false;
    }
    const std::uint32_t planetBytes =
        planetCellCount_ * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUBufferRegion source{planetCellStateBuffers_[activePlanetBufferIndex_], 0U, planetBytes};
    SDL_GPUTransferBufferLocation destination{planetDownloadBuffer_, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice_, fence);
    }
    if (void* mappedPlanet = SDL_MapGPUTransferBuffer(gpuDevice_, planetDownloadBuffer_, false)) {
        std::memcpy(planetReadbackScratch_.data(), mappedPlanet, planetBytes);
        SDL_UnmapGPUTransferBuffer(gpuDevice_, planetDownloadBuffer_);
        applyPlanetSnapshotToWorldState(worldState, planetReadbackScratch_);
        return true;
    }
    return false;
}

void GpuSimulationEngine::preparePendingSurfaceTransition(engine::world::SimulationWorldState& worldState) {
    if (gpuDevice_ == nullptr || !worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        return;
    }

    const auto transition = worldState.pendingSurfaceTransition;
    worldState.pendingSurfaceTransition.pendingRegionSwitch = false;
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    // Key cache snapshots by committed GPU timeline events actually executed so far (immune to call order).
    const std::uint64_t executedStepCount = static_cast<std::uint64_t>(committedSimulationEvents_.size());

    // 1. Save departing live GPU surface snapshot + boundary ledger into the LRU cache.
    std::vector<engine::gpu::GpuSurfaceCellState> departingSnapshot;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> departingLedger{};
    if (downloadActiveSurfaceStates(departingSnapshot) && downloadSurfaceBoundaryLedger(departingLedger)) {
        auto existingDeparting = std::find_if(
            surfaceRegionCache_.begin(),
            surfaceRegionCache_.end(),
            [&](const CachedSurfaceRegion& entry) {
                return computeGreatCircleDistanceMeters(
                           entry.surfaceAnchor.anchorDirection,
                           transition.previousAnchor.anchorDirection,
                           planetRadius
                       ) < 1.0;
            }
        );
        if (existingDeparting != surfaceRegionCache_.end()) {
            existingDeparting->surfaceAnchor = transition.previousAnchor;
            existingDeparting->savedCompletedStepCount = executedStepCount;
            existingDeparting->savedElapsedTimeSeconds = worldState.elapsedSimulationSeconds;
            existingDeparting->lastUsedSequenceNumber = ++cacheAccessSequenceCounter_;
            existingDeparting->domainShiftRemainderEastMeters = domainShiftRemainderEastMeters_;
            existingDeparting->domainShiftRemainderNorthMeters = domainShiftRemainderNorthMeters_;
            existingDeparting->boundaryLedger = departingLedger;
            existingDeparting->surfaceCellStates = std::move(departingSnapshot);
        } else {
            if (surfaceRegionCache_.size() >= kMaximumCachedSurfaceRegions) {
                auto oldestEntry = std::min_element(
                    surfaceRegionCache_.begin(),
                    surfaceRegionCache_.end(),
                    [](const CachedSurfaceRegion& first, const CachedSurfaceRegion& second) {
                        return first.lastUsedSequenceNumber < second.lastUsedSequenceNumber;
                    }
                );
                surfaceRegionCache_.erase(oldestEntry);
            }
            surfaceRegionCache_.push_back(CachedSurfaceRegion{
                transition.previousAnchor,
                executedStepCount,
                worldState.elapsedSimulationSeconds,
                ++cacheAccessSequenceCounter_,
                domainShiftRemainderEastMeters_,
                domainShiftRemainderNorthMeters_,
                departingLedger,
                std::move(departingSnapshot),
            });
        }
    }

    // 2. Restore visited region from cache and replay the EXACT committed step sequence on GPU.
    auto cachedTarget = std::find_if(
        surfaceRegionCache_.begin(),
        surfaceRegionCache_.end(),
        [&](const CachedSurfaceRegion& entry) {
            return computeGreatCircleDistanceMeters(
                       entry.surfaceAnchor.anchorDirection,
                       transition.targetAnchor.anchorDirection,
                       planetRadius
                   ) < 1.0;
        }
    );

    if (cachedTarget != surfaceRegionCache_.end()) {
        cachedTarget->lastUsedSequenceNumber = ++cacheAccessSequenceCounter_;
        domainShiftRemainderEastMeters_ = cachedTarget->domainShiftRemainderEastMeters;
        domainShiftRemainderNorthMeters_ = cachedTarget->domainShiftRemainderNorthMeters;
        uploadSurfaceStatesBlocking(cachedTarget->surfaceCellStates);
        uploadSurfaceBoundaryLedgerBlocking(cachedTarget->boundaryLedger);

        const std::size_t replayStart = static_cast<std::size_t>(cachedTarget->savedCompletedStepCount);
        const std::size_t replayEnd = committedSimulationEvents_.size();
        for (std::size_t batchStart = replayStart; batchStart < replayEnd; batchStart += kReplayStepsPerCommandBuffer) {
            const std::size_t batchEnd = std::min(batchStart + kReplayStepsPerCommandBuffer, replayEnd);
            SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
            for (std::size_t eventIndex = batchStart; eventIndex < batchEnd; ++eventIndex) {
                const CommittedSimulationEvent& event = committedSimulationEvents_[eventIndex];
                if (event.isRadiativeCoolingEvent) {
                    dispatchSurfaceRadiativeCoolingPass(replayCommandBuffer, worldState, event.deltaSeconds);
                } else {
                    dispatchSurfacePhysicsSubsteps(replayCommandBuffer, worldState, event.deltaSeconds);
                }
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
            if (fence != nullptr) {
                SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1U);
                SDL_ReleaseGPUFence(gpuDevice_, fence);
            }
        }
        return;
    }

    // 3. Unvisited region: sync live GPU planet state at current time t and build strictly zero-mean domains.
    domainShiftRemainderEastMeters_.fill(0.0);
    domainShiftRemainderNorthMeters_.fill(0.0);
    if (std::abs(worldState.elapsedSimulationSeconds - worldState.lastSyncedPlanetTimeSeconds) > 1.0e-9) {
        syncCurrentPlanetStateBlocking(worldState);
    }
    const auto initializedSurface = engine::gpu::buildGpuInitialSurfaceDomains(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        transition.targetAnchor,
        worldState.elapsedSimulationSeconds,
        *worldState.performanceThreadPool
    );
    uploadSurfaceStatesBlocking(initializedSurface);
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};
    uploadSurfaceBoundaryLedgerBlocking(zeroLedger);
}

void GpuSimulationEngine::dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr) {
        return;
    }

    if (worldState.requiresGpuPlanetReset) {
        committedSimulationEvents_.clear();
        accumulatedSurfaceRadiationSeconds_ = 0.0;
        surfaceRegionCache_.clear();
        const auto resetPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
        uploadBufferWithinCommandBuffer(
            commandBuffer,
            planetCellStateBuffers_[activePlanetBufferIndex_],
            planetUploadStagingBuffer_,
            resetPlanetStates.data(),
            static_cast<std::uint32_t>(resetPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState))
        );
        worldState.requiresGpuPlanetReset = false;
    }

    if (worldState.requiresGpuSurfaceReset) {
        surfaceRegionCache_.clear();
        const auto resetSurfaceStates = engine::gpu::buildGpuInitialSurfaceDomains(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            worldState.surfaceAnchor,
            worldState.elapsedSimulationSeconds,
            *worldState.performanceThreadPool
        );
        uploadBufferWithinCommandBuffer(
            commandBuffer,
            surfaceCellStateBuffers_[activeSurfaceBufferIndex_],
            surfaceUploadStagingBuffer_,
            resetSurfaceStates.data(),
            static_cast<std::uint32_t>(resetSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState))
        );
        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};
        uploadBufferWithinCommandBuffer(
            commandBuffer,
            domainBoundaryLedgerBuffer_,
            ledgerUploadStagingBuffer_,
            zeroLedger.data(),
            static_cast<std::uint32_t>(zeroLedger.size() * sizeof(SurfaceDomainLedgerEntry))
        );
        domainShiftRemainderEastMeters_.fill(0.0);
        domainShiftRemainderNorthMeters_.fill(0.0);
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
        worldState.requiresGpuSurfaceReset = false;
    }

    // 1. Coordinate-preserving non-wrapping GPU shift across all 4 live domains.
    if (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 || std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6) {
        SurfaceShiftUniforms shiftUniforms{};
        shiftUniforms.domainSpacingsMeters = glm::vec4{
            engine::gpu::gpuSurfaceDomainSpacingMeters[0],
            engine::gpu::gpuSurfaceDomainSpacingMeters[1],
            engine::gpu::gpuSurfaceDomainSpacingMeters[2],
            engine::gpu::gpuSurfaceDomainSpacingMeters[3],
        };
        shiftUniforms.domainReferenceDepthsMeters = glm::vec4{
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
        };

        bool anyDomainShifted = false;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            shiftUniforms.preShiftRemainderEastMeters[static_cast<int>(domainIndex)] =
                static_cast<float>(domainShiftRemainderEastMeters_[domainIndex]);
            shiftUniforms.preShiftRemainderNorthMeters[static_cast<int>(domainIndex)] =
                static_cast<float>(domainShiftRemainderNorthMeters_[domainIndex]);

            domainShiftRemainderEastMeters_[domainIndex] += worldState.pendingGpuShiftEastMeters;
            domainShiftRemainderNorthMeters_[domainIndex] += worldState.pendingGpuShiftNorthMeters;
            const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const std::int32_t shiftEast = static_cast<std::int32_t>(std::llround(domainShiftRemainderEastMeters_[domainIndex] / spacing));
            const std::int32_t shiftNorth = static_cast<std::int32_t>(std::llround(domainShiftRemainderNorthMeters_[domainIndex] / spacing));
            domainShiftRemainderEastMeters_[domainIndex] -= static_cast<double>(shiftEast) * spacing;
            domainShiftRemainderNorthMeters_[domainIndex] -= static_cast<double>(shiftNorth) * spacing;
            shiftUniforms.shiftColumnsEastPerDomain[static_cast<int>(domainIndex)] = shiftEast;
            shiftUniforms.shiftColumnsNorthPerDomain[static_cast<int>(domainIndex)] = shiftNorth;
            anyDomainShifted = anyDomainShifted || (shiftEast != 0 || shiftNorth != 0);
        }
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;

        if (anyDomainShifted) {
            const auto anchorPlanetSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.currentPlanetState,
                worldState.surfaceAnchor.anchorDirection
            );
            shiftUniforms.planetFallbackState = glm::vec4{
                0.0f,
                static_cast<float>(anchorPlanetSample.temperatureKelvin),
                static_cast<float>(
                    derivean::simulation::material::computeGpuMaterialTableIndex(worldState.currentPlanetState.primaryFluidMaterial)
                ),
                static_cast<float>(anchorPlanetSample.bedrockElevationMeters),
            };

            const std::uint32_t nextSurfaceIndex = 1U - activeSurfaceBufferIndex_;
            SDL_GPUStorageBufferReadWriteBinding outputBindings[2] = {
                SDL_GPUStorageBufferReadWriteBinding{surfaceCellStateBuffers_[nextSurfaceIndex], false},
                SDL_GPUStorageBufferReadWriteBinding{groupFluxScratchBuffer_, false},
            };
            SDL_GPUComputePass* shiftPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputBindings, 2U);
            SDL_BindGPUComputePipeline(shiftPass, surfaceFluidShiftPipeline_);
            SDL_GPUBuffer* inputBuffer = surfaceCellStateBuffers_[activeSurfaceBufferIndex_];
            SDL_BindGPUComputeStorageBuffers(shiftPass, 0U, &inputBuffer, 1U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &shiftUniforms, sizeof(shiftUniforms));
            SDL_DispatchGPUCompute(shiftPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
            SDL_EndGPUComputePass(shiftPass);
            activeSurfaceBufferIndex_ = nextSurfaceIndex;

            for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                dispatchLedgerAccumulation(commandBuffer, domainIndex, domainIndex * kGroupsPerDomain, kGroupsPerDomain);
            }
        }
    }

    bool forcePlanetDiagnosticsReadback = requestPlanetDiagnosticsReadback;

    if (worldState.pendingRadiativeTimeJumpSeconds > 0.0) {
        const double jumpSeconds = worldState.pendingRadiativeTimeJumpSeconds;
        worldState.pendingRadiativeTimeJumpSeconds = 0.0;
        dispatchRadiativeTimeJump(commandBuffer, worldState, jumpSeconds);
        forcePlanetDiagnosticsReadback = true;
    }

    if (stepDeltaSeconds > 0.0) {
        lastPlanetStepDeltaSeconds_ = stepDeltaSeconds;
        committedSimulationEvents_.push_back(CommittedSimulationEvent{stepDeltaSeconds, false});

        // 2. Global SCVT Planet GPU Compute: Pass A (122,880 edge fluxes) -> Pass B (40,962 cell updates).
        {
            SDL_GPUStorageBufferReadWriteBinding fluxBinding{planetEdgeFluxBuffer_, false};
            SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
            SDL_BindGPUComputePipeline(fluxPass, planetEdgeFluxPipeline_);
            SDL_GPUBuffer* readOnlyBuffers[2] = {planetEdgeBuffer_, planetCellStateBuffers_[activePlanetBufferIndex_]};
            SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 2U);

            PlanetEdgeFluxUniforms edgeUniforms{};
            edgeUniforms.edgeCount = planetEdgeCount_;
            edgeUniforms.gravityMetersPerSecondSquared =
                static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &edgeUniforms, sizeof(edgeUniforms));
            SDL_DispatchGPUCompute(fluxPass, (planetEdgeCount_ + 63U) / 64U, 1U, 1U);
            SDL_EndGPUComputePass(fluxPass);
        }
        {
            const std::uint32_t nextPlanetIndex = 1U - activePlanetBufferIndex_;
            SDL_GPUStorageBufferReadWriteBinding cellBinding{planetCellStateBuffers_[nextPlanetIndex], false};
            SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &cellBinding, 1U);
            SDL_BindGPUComputePipeline(cellPass, planetCellUpdatePipeline_);
            SDL_GPUBuffer* readOnlyBuffers[5] = {
                planetTopologyBuffer_,
                planetEdgeBuffer_,
                planetCellStateBuffers_[activePlanetBufferIndex_],
                planetEdgeFluxBuffer_,
                materialTableBuffer_,
            };
            SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 5U);

            PlanetCellUpdateUniforms cellUniforms{};
            cellUniforms.cellCount = planetCellCount_;
            cellUniforms.stepDeltaSeconds = static_cast<float>(stepDeltaSeconds);
            cellUniforms.gravityMetersPerSecondSquared =
                static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
            cellUniforms.minimumTurbulentDragCoefficient =
                static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient);
            cellUniforms.spaceBackgroundTemperatureKelvin =
                static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
            cellUniforms.radiativeCoolingEnabledFlag =
                worldState.planetConfiguration.enableRadiativeCoolingToSpace ? 1.0f : 0.0f;
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cellUniforms, sizeof(cellUniforms));
            SDL_DispatchGPUCompute(cellPass, (planetCellCount_ + 63U) / 64U, 1U, 1U);
            SDL_EndGPUComputePass(cellPass);
            activePlanetBufferIndex_ = nextPlanetIndex;
        }

        // 3. 4-Domain Two-Way Coupled GPU Surface Continuum + V-cycle coupling + boundary ledger.
        dispatchSurfacePhysicsSubsteps(commandBuffer, worldState, stepDeltaSeconds);

        // Apply real-time surface radiative cooling once accumulated time exceeds 2.0 s (>2 FP32 ULPs on all 4 domains).
        if (worldState.planetConfiguration.enableRadiativeCoolingToSpace) {
            accumulatedSurfaceRadiationSeconds_ += stepDeltaSeconds;
            if (accumulatedSurfaceRadiationSeconds_ >= 2.0) {
                const double radiationDeltaSeconds = accumulatedSurfaceRadiationSeconds_;
                accumulatedSurfaceRadiationSeconds_ = 0.0;
                committedSimulationEvents_.push_back(CommittedSimulationEvent{radiationDeltaSeconds, true});
                dispatchSurfaceRadiativeCoolingPass(commandBuffer, worldState, radiationDeltaSeconds);
            }
        }
    }

    // 4. GPU Surface Raymarch Probe.
    {
        SDL_GPUStorageBufferReadWriteBinding probeBinding{probeOutputBuffer_, true};
        SDL_GPUComputePass* probePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &probeBinding, 1U);
        SDL_BindGPUComputePipeline(probePass, surfaceProbePipeline_);
        SDL_GPUBuffer* inputBuffer = surfaceCellStateBuffers_[activeSurfaceBufferIndex_];
        SDL_BindGPUComputeStorageBuffers(probePass, 0U, &inputBuffer, 1U);

        SurfaceProbeUniforms probeUniforms{};
        probeUniforms.rayOriginMeters = glm::vec4{
            cameraRayOriginMeters,
            static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
        };
        probeUniforms.rayDirectionUnit = glm::vec4{cameraRayDirectionUnit, 16300.0f};
        probeUniforms.domainSpacingsMeters = glm::vec4{
            engine::gpu::gpuSurfaceDomainSpacingMeters[0],
            engine::gpu::gpuSurfaceDomainSpacingMeters[1],
            engine::gpu::gpuSurfaceDomainSpacingMeters[2],
            engine::gpu::gpuSurfaceDomainSpacingMeters[3],
        };
        probeUniforms.domainReferenceDepthsMeters = glm::vec4{
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
            engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
        };
        probeUniforms.playerPositionAndPadding = glm::vec4{
            worldState.cameraState.surfacePositionMeters.x,
            -worldState.cameraState.surfacePositionMeters.z,
            0.0f,
            0.0f,
        };
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &probeUniforms, sizeof(probeUniforms));
        SDL_DispatchGPUCompute(probePass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(probePass);
    }

    // 5. Async GPU -> CPU readback of the 64-byte probe (and periodic 1.9 MB planet snapshot).
    {
        SDL_GPUCopyPass* readbackCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
        SDL_GPUBufferRegion probeSource{
            probeOutputBuffer_,
            0U,
            static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceProbeResult))
        };
        SDL_GPUTransferBufferLocation probeDestination{probeDownloadBuffers_[nextProbeBufferIndex_], 0U};
        SDL_DownloadFromGPUBuffer(readbackCopyPass, &probeSource, &probeDestination);

        lastDispatchedIncludedPlanetSnapshot_ = false;
        if (forcePlanetDiagnosticsReadback && !pendingReadbackIncludesPlanetSnapshot_) {
            const std::uint32_t planetBytes =
                planetCellCount_ * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
            SDL_GPUBufferRegion planetSource{planetCellStateBuffers_[activePlanetBufferIndex_], 0U, planetBytes};
            SDL_GPUTransferBufferLocation planetDestination{planetDownloadBuffer_, 0U};
            SDL_DownloadFromGPUBuffer(readbackCopyPass, &planetSource, &planetDestination);
            lastDispatchedIncludedPlanetSnapshot_ = true;
        }
        SDL_EndGPUCopyPass(readbackCopyPass);
    }
}

void GpuSimulationEngine::trackSubmittedFence(
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy
) noexcept {
    if (submittedFence == nullptr) {
        return;
    }
    if (pendingReadbackFence_ != nullptr) {
        SDL_ReleaseGPUFence(gpuDevice_, pendingReadbackFence_);
    }
    pendingReadbackFence_ = submittedFence;
    pendingProbeBufferIndex_ = nextProbeBufferIndex_;
    nextProbeBufferIndex_ = 1U - nextProbeBufferIndex_;
    pendingReadbackIncludesPlanetSnapshot_ =
        includedPlanetDiagnosticsCopy || lastDispatchedIncludedPlanetSnapshot_;
    lastDispatchedIncludedPlanetSnapshot_ = false;
}

void GpuSimulationEngine::pollCompletedReadbacks(
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion
) {
    if (gpuDevice_ == nullptr || pendingReadbackFence_ == nullptr) {
        return;
    }
    if (waitForCompletion) {
        SDL_WaitForGPUFences(gpuDevice_, true, &pendingReadbackFence_, 1U);
    } else if (!SDL_QueryGPUFence(gpuDevice_, pendingReadbackFence_)) {
        return;
    }

    if (void* mappedProbe = SDL_MapGPUTransferBuffer(gpuDevice_, probeDownloadBuffers_[pendingProbeBufferIndex_], false)) {
        std::memcpy(&latestProbeResult_, mappedProbe, sizeof(engine::gpu::GpuSurfaceProbeResult));
        SDL_UnmapGPUTransferBuffer(gpuDevice_, probeDownloadBuffers_[pendingProbeBufferIndex_]);
    }

    if (pendingReadbackIncludesPlanetSnapshot_) {
        const std::uint32_t planetBytes =
            planetCellCount_ * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
        if (void* mappedPlanet = SDL_MapGPUTransferBuffer(gpuDevice_, planetDownloadBuffer_, false)) {
            std::memcpy(planetReadbackScratch_.data(), mappedPlanet, planetBytes);
            SDL_UnmapGPUTransferBuffer(gpuDevice_, planetDownloadBuffer_);
            applyPlanetSnapshotToWorldState(worldState, planetReadbackScratch_);
        }
        pendingReadbackIncludesPlanetSnapshot_ = false;
    }

    SDL_ReleaseGPUFence(gpuDevice_, pendingReadbackFence_);
    pendingReadbackFence_ = nullptr;
}

} // namespace derivean::render::simulation
