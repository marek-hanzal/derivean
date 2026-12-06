// Cohesive GPU Compute orchestrator for SCVT global planet and 4-domain surface physics (335 lines).
#include "simulation/service/GpuSimulationEngine.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "simulation/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "simulation/type/PlanetCellUpdateUniforms.hpp"
#include "simulation/type/PlanetEdgeFluxUniforms.hpp"
#include "simulation/type/SurfaceCouplingUniforms.hpp"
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
        .resourcePath = "shader/simulation/PlanetMagmaEdgeFlux.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    planetCellUpdatePipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/PlanetMagmaCellUpdate.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    surfaceFluidStepPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceFluidStep.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    surfaceFluidCouplePipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceFluidCouple.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    surfaceFluidShiftPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceFluidShift.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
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
        surfaceFluidStepPipeline_ == nullptr || surfaceFluidCouplePipeline_ == nullptr ||
        surfaceFluidShiftPipeline_ == nullptr || surfaceProbePipeline_ == nullptr) {
        shutdown();
        return false;
    }

    const auto edgeGeometry = engine::gpu::buildGpuPlanetEdgeGeometry(worldState.planetGrid);
    const auto cellTopology = engine::gpu::buildGpuPlanetCellTopology(worldState.planetGrid, worldState.planetConfiguration);
    const auto initialPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
    const auto globeVertices = engine::gpu::buildGpuPlanetGlobeVertices(worldState.planetGrid);
    const auto initialSurfaceStates = engine::gpu::buildGpuInitialSurfaceDomains(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState,
        worldState.surfaceAnchor,
        *worldState.performanceThreadPool
    );

    planetCellCount_ = static_cast<std::uint32_t>(initialPlanetStates.size());
    planetEdgeCount_ = static_cast<std::uint32_t>(edgeGeometry.size());
    planetGlobeVertexCount_ = static_cast<std::uint32_t>(globeVertices.size());
    planetReadbackScratch_.resize(planetCellCount_);

    const std::uint32_t edgeBytes = static_cast<std::uint32_t>(edgeGeometry.size() * sizeof(engine::gpu::GpuPlanetEdgeGeometry));
    const std::uint32_t topologyBytes = static_cast<std::uint32_t>(cellTopology.size() * sizeof(engine::gpu::GpuPlanetCellTopology));
    const std::uint32_t globeVertexBytes = static_cast<std::uint32_t>(globeVertices.size() * sizeof(engine::gpu::GpuPlanetGlobeVertex));
    const std::uint32_t planetStateBytes = static_cast<std::uint32_t>(initialPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t edgeFluxBytes = planetEdgeCount_ * kEdgeFluxBytesPerEdge;
    const std::uint32_t surfaceStateBytes = static_cast<std::uint32_t>(initialSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState));

    const SDL_GPUBufferUsageFlags planetStateUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    const SDL_GPUBufferUsageFlags surfaceStateUsage = planetStateUsage;

    planetEdgeBuffer_ = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, edgeGeometry.data(), edgeBytes);
    planetTopologyBuffer_ = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, cellTopology.data(), topologyBytes);
    planetGlobeVertexBuffer_ = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, globeVertices.data(), globeVertexBytes);
    planetEdgeFluxBuffer_ = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        nullptr,
        edgeFluxBytes
    );
    planetCellStateBuffers_[0] = graphicsDevice.createInitializedStorageBuffer(planetStateUsage, initialPlanetStates.data(), planetStateBytes);
    planetCellStateBuffers_[1] = graphicsDevice.createInitializedStorageBuffer(planetStateUsage, initialPlanetStates.data(), planetStateBytes);
    surfaceCellStateBuffers_[0] = graphicsDevice.createInitializedStorageBuffer(surfaceStateUsage, initialSurfaceStates.data(), surfaceStateBytes);
    surfaceCellStateBuffers_[1] = graphicsDevice.createInitializedStorageBuffer(surfaceStateUsage, initialSurfaceStates.data(), surfaceStateBytes);
    probeOutputBuffer_ = graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        nullptr,
        static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceProbeResult))
    );

    SDL_GPUTransferBufferCreateInfo planetUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, planetStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo surfaceUploadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, surfaceStateBytes, 0U};
    SDL_GPUTransferBufferCreateInfo probeDownloadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceProbeResult)),
        0U
    };
    SDL_GPUTransferBufferCreateInfo planetDownloadInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, planetStateBytes, 0U};

    planetUploadStagingBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &planetUploadInfo);
    surfaceUploadStagingBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &surfaceUploadInfo);
    probeDownloadBuffers_[0] = SDL_CreateGPUTransferBuffer(gpuDevice_, &probeDownloadInfo);
    probeDownloadBuffers_[1] = SDL_CreateGPUTransferBuffer(gpuDevice_, &probeDownloadInfo);
    planetDownloadBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &planetDownloadInfo);

    if (planetEdgeBuffer_ == nullptr || planetTopologyBuffer_ == nullptr || planetGlobeVertexBuffer_ == nullptr ||
        planetEdgeFluxBuffer_ == nullptr || planetCellStateBuffers_[0] == nullptr || planetCellStateBuffers_[1] == nullptr ||
        surfaceCellStateBuffers_[0] == nullptr || surfaceCellStateBuffers_[1] == nullptr || probeOutputBuffer_ == nullptr ||
        planetUploadStagingBuffer_ == nullptr || surfaceUploadStagingBuffer_ == nullptr ||
        probeDownloadBuffers_[0] == nullptr || probeDownloadBuffers_[1] == nullptr || planetDownloadBuffer_ == nullptr) {
        std::fprintf(stderr, "[render] Failed to allocate GPU simulation buffers.\n");
        shutdown();
        return false;
    }

    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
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
    releasePipelineIfValid(gpuDevice_, surfaceFluidStepPipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceFluidCouplePipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceFluidShiftPipeline_);
    releasePipelineIfValid(gpuDevice_, surfaceProbePipeline_);

    releaseBufferIfValid(gpuDevice_, planetEdgeBuffer_);
    releaseBufferIfValid(gpuDevice_, planetTopologyBuffer_);
    releaseBufferIfValid(gpuDevice_, planetGlobeVertexBuffer_);
    releaseBufferIfValid(gpuDevice_, planetEdgeFluxBuffer_);
    releaseBufferIfValid(gpuDevice_, planetCellStateBuffers_[0]);
    releaseBufferIfValid(gpuDevice_, planetCellStateBuffers_[1]);
    releaseBufferIfValid(gpuDevice_, surfaceCellStateBuffers_[0]);
    releaseBufferIfValid(gpuDevice_, surfaceCellStateBuffers_[1]);
    releaseBufferIfValid(gpuDevice_, probeOutputBuffer_);

    releaseTransferIfValid(gpuDevice_, planetUploadStagingBuffer_);
    releaseTransferIfValid(gpuDevice_, surfaceUploadStagingBuffer_);
    releaseTransferIfValid(gpuDevice_, probeDownloadBuffers_[0]);
    releaseTransferIfValid(gpuDevice_, probeDownloadBuffers_[1]);
    releaseTransferIfValid(gpuDevice_, planetDownloadBuffer_);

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

void GpuSimulationEngine::dispatchSurfaceCouplingPair(
    SDL_GPUCommandBuffer* commandBuffer,
    std::uint32_t fineDomainIndex,
    std::uint32_t coarseDomainIndex,
    std::uint32_t couplingDirection
) const {
    SDL_GPUStorageBufferReadWriteBinding rwBinding{surfaceCellStateBuffers_[activeSurfaceBufferIndex_], false};
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &rwBinding, 1U);
    SDL_BindGPUComputePipeline(pass, surfaceFluidCouplePipeline_);

    SurfaceCouplingUniforms uniforms{};
    uniforms.fineDomainIndex = fineDomainIndex;
    uniforms.coarseDomainIndex = coarseDomainIndex;
    uniforms.couplingDirection = couplingDirection;
    uniforms.fineReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[fineDomainIndex];
    uniforms.coarseReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[coarseDomainIndex];
    uniforms.boundaryBlendWeight = 0.45f;
    uniforms.restrictionBlendWeight = 0.35f;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    const std::uint32_t dispatchGroupsXY =
        (couplingDirection == 1U) ? 8U : (engine::gpu::gpuSurfaceDomainDimension / 8U);
    SDL_DispatchGPUCompute(pass, dispatchGroupsXY, dispatchGroupsXY, 1U);
    SDL_EndGPUComputePass(pass);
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
        const auto resetSurfaceStates = engine::gpu::buildGpuInitialSurfaceDomains(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.initialPlanetState,
            worldState.surfaceAnchor,
            *worldState.performanceThreadPool
        );
        uploadBufferWithinCommandBuffer(
            commandBuffer,
            surfaceCellStateBuffers_[activeSurfaceBufferIndex_],
            surfaceUploadStagingBuffer_,
            resetSurfaceStates.data(),
            static_cast<std::uint32_t>(resetSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState))
        );
        domainShiftRemainderEastMeters_.fill(0.0);
        domainShiftRemainderNorthMeters_.fill(0.0);
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
        worldState.requiresGpuSurfaceReset = false;
    }

    // 1. Apply continuous spherical walking shift to all 4 GPU domains when player crosses column boundaries.
    if (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 || std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6) {
        SurfaceShiftUniforms shiftUniforms{};
        bool anyDomainShifted = false;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            domainShiftRemainderEastMeters_[domainIndex] += worldState.pendingGpuShiftEastMeters;
            domainShiftRemainderNorthMeters_[domainIndex] += worldState.pendingGpuShiftNorthMeters;
            const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const std::int32_t shiftEast = static_cast<std::int32_t>(std::trunc(domainShiftRemainderEastMeters_[domainIndex] / spacing));
            const std::int32_t shiftNorth = static_cast<std::int32_t>(std::trunc(domainShiftRemainderNorthMeters_[domainIndex] / spacing));
            domainShiftRemainderEastMeters_[domainIndex] -= static_cast<double>(shiftEast) * spacing;
            domainShiftRemainderNorthMeters_[domainIndex] -= static_cast<double>(shiftNorth) * spacing;
            shiftUniforms.shiftColumnsEastPerDomain[static_cast<int>(domainIndex)] = shiftEast;
            shiftUniforms.shiftColumnsNorthPerDomain[static_cast<int>(domainIndex)] = shiftNorth;
            anyDomainShifted = anyDomainShifted || (shiftEast != 0 || shiftNorth != 0);
        }
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;

        if (anyDomainShifted) {
            const std::uint32_t nextSurfaceIndex = 1U - activeSurfaceBufferIndex_;
            SDL_GPUStorageBufferReadWriteBinding outputBinding{surfaceCellStateBuffers_[nextSurfaceIndex], false};
            SDL_GPUComputePass* shiftPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
            SDL_BindGPUComputePipeline(shiftPass, surfaceFluidShiftPipeline_);
            SDL_GPUBuffer* inputBuffer = surfaceCellStateBuffers_[activeSurfaceBufferIndex_];
            SDL_BindGPUComputeStorageBuffers(shiftPass, 0U, &inputBuffer, 1U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &shiftUniforms, sizeof(shiftUniforms));
            SDL_DispatchGPUCompute(shiftPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
            SDL_EndGPUComputePass(shiftPass);
            activeSurfaceBufferIndex_ = nextSurfaceIndex;
        }
    }

    if (stepDeltaSeconds > 0.0) {
        lastPlanetStepDeltaSeconds_ = stepDeltaSeconds;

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
            SDL_GPUBuffer* readOnlyBuffers[4] = {
                planetTopologyBuffer_,
                planetEdgeBuffer_,
                planetCellStateBuffers_[activePlanetBufferIndex_],
                planetEdgeFluxBuffer_,
            };
            SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 4U);

            const auto magmaProperties = derivean::simulation::material::getMaterialProperties(
                derivean::simulation::material::MaterialIdentifier::SilicateMagma
            );
            PlanetCellUpdateUniforms cellUniforms{};
            cellUniforms.cellCount = planetCellCount_;
            cellUniforms.stepDeltaSeconds = static_cast<float>(stepDeltaSeconds);
            cellUniforms.turbulentDragCoefficient =
                static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient);
            cellUniforms.inverseReferenceDensity =
                static_cast<float>(1.0 / magmaProperties.referenceDensityKilogramsPerCubicMeter);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cellUniforms, sizeof(cellUniforms));
            SDL_DispatchGPUCompute(cellPass, (planetCellCount_ + 63U) / 64U, 1U, 1U);
            SDL_EndGPUComputePass(cellPass);
            activePlanetBufferIndex_ = nextPlanetIndex;
        }

        // 3. Per-domain substepped GPU Surface Continuum (Domain 0 uses odd substep count so all 4 domains
        //    land in the same ping-pong buffer while Domains 1..3 run only 1 substep per frame -> 2.7x faster).
        std::uint32_t domainZeroSubsteps =
            std::clamp(static_cast<std::uint32_t>(std::ceil(stepDeltaSeconds / 0.0048)), 1U, 11U);
        if ((domainZeroSubsteps & 1U) == 0U) {
            domainZeroSubsteps += 1U;
        }
        const float domainZeroDeltaSeconds =
            static_cast<float>(stepDeltaSeconds / static_cast<double>(domainZeroSubsteps));
        const float coarseDomainDeltaSeconds = static_cast<float>(stepDeltaSeconds);

        const auto magmaProperties = derivean::simulation::material::getMaterialProperties(
            derivean::simulation::material::MaterialIdentifier::SilicateMagma
        );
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
            static_cast<float>(1.0 / magmaProperties.referenceDensityKilogramsPerCubicMeter),
            0.0f,
        };

        for (std::uint32_t substepIndex = 0U; substepIndex < domainZeroSubsteps; ++substepIndex) {
            const std::uint32_t nextSurfaceIndex = 1U - activeSurfaceBufferIndex_;
            const std::uint32_t dispatchDomainCount =
                (substepIndex == 0U) ? engine::gpu::gpuSurfaceDomainCount : 1U;
            SDL_GPUStorageBufferReadWriteBinding outputBinding{surfaceCellStateBuffers_[nextSurfaceIndex], false};
            SDL_GPUComputePass* stepPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
            SDL_BindGPUComputePipeline(stepPass, surfaceFluidStepPipeline_);
            SDL_GPUBuffer* inputBuffer = surfaceCellStateBuffers_[activeSurfaceBufferIndex_];
            SDL_BindGPUComputeStorageBuffers(stepPass, 0U, &inputBuffer, 1U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
            SDL_DispatchGPUCompute(stepPass, 64U, 64U, dispatchDomainCount);
            SDL_EndGPUComputePass(stepPass);
            activeSurfaceBufferIndex_ = nextSurfaceIndex;
        }

        // 4. Race-free two-way AMR coupling: Direction 0 (Coarse -> Fine halo) then Direction 1 (Fine -> Coarse 8x8).
        for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
            dispatchSurfaceCouplingPair(commandBuffer, fineDomain, fineDomain + 1U, 0U);
        }
        for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
            dispatchSurfaceCouplingPair(commandBuffer, fineDomain, fineDomain + 1U, 1U);
        }
    }

    // 5. GPU Surface Raymarch Probe (crosshair inspection + Walk-mode foot elevation).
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

    // 6. Async GPU -> CPU readback of the 64-byte probe (and periodic 1.3 MB planet conservation snapshot).
    {
        SDL_GPUCopyPass* readbackCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
        SDL_GPUBufferRegion probeSource{
            probeOutputBuffer_,
            0U,
            static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceProbeResult))
        };
        SDL_GPUTransferBufferLocation probeDestination{probeDownloadBuffers_[nextProbeBufferIndex_], 0U};
        SDL_DownloadFromGPUBuffer(readbackCopyPass, &probeSource, &probeDestination);

        if (requestPlanetDiagnosticsReadback && !pendingReadbackIncludesPlanetSnapshot_) {
            const std::uint32_t planetBytes =
                planetCellCount_ * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
            SDL_GPUBufferRegion planetSource{planetCellStateBuffers_[activePlanetBufferIndex_], 0U, planetBytes};
            SDL_GPUTransferBufferLocation planetDestination{planetDownloadBuffer_, 0U};
            SDL_DownloadFromGPUBuffer(readbackCopyPass, &planetSource, &planetDestination);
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
    pendingReadbackIncludesPlanetSnapshot_ = includedPlanetDiagnosticsCopy;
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

            worldState.latestPlanetDiagnostics = computeGpuPlanetDiagnostics(
                worldState.planetGrid,
                worldState.planetConfiguration,
                planetReadbackScratch_,
                worldState.initialPlanetState.initialTotalMagmaMassKilograms,
                worldState.initialPlanetState.initialTotalThermalEnergyJoules,
                worldState.elapsedSimulationSeconds,
                worldState.completedSimulationSteps,
                lastPlanetStepDeltaSeconds_,
                worldState.efficiencyThreadPool.get()
            );
        }
        pendingReadbackIncludesPlanetSnapshot_ = false;
    }

    SDL_ReleaseGPUFence(gpuDevice_, pendingReadbackFence_);
    pendingReadbackFence_ = nullptr;
}

} // namespace derivean::render::simulation
