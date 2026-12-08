// Cohesive GPU surface compute pass dispatchers: domain initialization, substepped physics, two-way coupling, reflux, atomic scratch-ledger shift, origin foot sync, and probe (1424 lines).
#include "simulation/fn/SurfaceComputeDispatch.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildHorizonSeamPatch.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "gpu/fn/DecodeGpuSurfaceProbeReadback.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "pipeline/type/SimulationPassIdentifier.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PrepareSurfaceBufferWrites.hpp"
#include "simulation/fn/SimulationExecutionPlanDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "simulation/type/SurfaceCouplingRefluxUniforms.hpp"
#include "simulation/type/SurfaceCouplingUniforms.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"
#include "simulation/type/SurfaceInitializeUniforms.hpp"
#include "simulation/type/SurfaceLedgerAccumulateUniforms.hpp"
#include "simulation/type/SurfaceProbeUniforms.hpp"
#include "simulation/type/SurfaceShiftUniforms.hpp"
#include "simulation/type/SurfaceStepUniforms.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>
#include <numbers>
#include <optional>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kGroupsPerDomain = 64U * 64U;
constexpr std::uint32_t kSummarizeExteriorMomentum = 2U;

bool dispatchAllDomainLedgerAccumulation(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    SDL_GPUBuffer* targetLedgerBuffer
) noexcept {
    if (commandBuffer == nullptr || targetLedgerBuffer == nullptr ||
        resources.surfaceLedgerAccumulatePipeline == nullptr ||
        resources.groupFluxScratchBuffer == nullptr) {
        return false;
    }
    SDL_GPUStorageBufferReadWriteBinding ledgerBinding{targetLedgerBuffer, false};
    SDL_GPUComputePass* accumulatePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &ledgerBinding, 1U);
    if (accumulatePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(accumulatePass, resources.surfaceLedgerAccumulatePipeline);
    SDL_GPUBuffer* scratchInput = resources.groupFluxScratchBuffer;
    SDL_BindGPUComputeStorageBuffers(accumulatePass, 0U, &scratchInput, 1U);

    // Each domain reads a disjoint [domainIndex * 4096, (domainIndex + 1) * 4096) slice of groupFluxScratchBuffer
    // and updates a disjoint SurfaceDomainLedgerEntry, so all 4 reductions share one
    // compute pass with zero inter-domain hazards and 3 fewer pass transitions per shift (#111 Pass 2).
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        SurfaceLedgerAccumulateUniforms accumulateUniforms{};
        accumulateUniforms.targetDomainIndex = domainIndex;
        accumulateUniforms.scratchStartOffset = domainIndex * kGroupsPerDomain;
        accumulateUniforms.scratchEntryCount = kGroupsPerDomain;
        accumulateUniforms.scratchRadiatedEnthalpyResidualStartOffset =
            engine::gpu::gpuSurfaceDomainCount * kGroupsPerDomain + accumulateUniforms.scratchStartOffset;
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &accumulateUniforms, sizeof(accumulateUniforms));
        SDL_DispatchGPUCompute(accumulatePass, 1U, 1U, 1U);
    }
    SDL_EndGPUComputePass(accumulatePass);
    return true;
}

void dispatchCouplingReflux(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceCouplingUniforms& coupling
) noexcept {
    SDL_GPUStorageBufferReadWriteBinding rwBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{activeDomainBoundaryLedgerBuffer(resources), false},
    };
    SDL_GPUComputePass* refluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, rwBindings, 2U);
    SDL_BindGPUComputePipeline(refluxPass, resources.surfaceCouplingRefluxPipeline);
    SDL_GPUBuffer* readOnlyBuffers[2] = {resources.groupFluxScratchBuffer, resources.materialTableBuffer};
    SDL_BindGPUComputeStorageBuffers(refluxPass, 0U, readOnlyBuffers, 2U);

    const float coarseSpacing = engine::gpu::gpuSurfaceDomainSpacingMeters[coupling.coarseDomainIndex];
    SurfaceCouplingRefluxUniforms refluxUniforms{};
    refluxUniforms.fineDomainIndex = coupling.fineDomainIndex;
    refluxUniforms.coarseDomainIndex = coupling.coarseDomainIndex;
    refluxUniforms.scratchStartOffset = coupling.scratchWriteStartOffset;
    refluxUniforms.scratchEntryCount = coupling.dispatchGroupCountX;
    refluxUniforms.coarseReferenceDepthMeters = coupling.coarseReferenceDepthMeters;
    refluxUniforms.coarseCellAreaSquareMeters = coarseSpacing * coarseSpacing;
    refluxUniforms.ringMinimumEastIndex = coupling.ringMinimumEastIndex;
    refluxUniforms.ringMaximumEastIndex = coupling.ringMaximumEastIndex;
    refluxUniforms.ringMinimumNorthIndex = coupling.ringMinimumNorthIndex;
    refluxUniforms.ringMaximumNorthIndex = coupling.ringMaximumNorthIndex;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &refluxUniforms, sizeof(refluxUniforms));
    SDL_DispatchGPUCompute(refluxPass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(refluxPass);
}

SurfaceCouplingUniforms buildSurfaceCouplingUniforms(
    const GpuSimulationResources& resources,
    std::uint32_t fineDomainIndex,
    std::uint32_t coarseDomainIndex,
    std::uint32_t couplingDirection,
    std::uint32_t scratchWriteStartOffset
) noexcept {
    const std::uint32_t targetDomainIndex = (couplingDirection == 0U) ? fineDomainIndex : coarseDomainIndex;
    const float targetSpacing = engine::gpu::gpuSurfaceDomainSpacingMeters[targetDomainIndex];
    const double coarseSpacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[coarseDomainIndex]);
    const double relativeOffsetEastCoarseCells =
        (resources.domainShiftRemainderEastMeters[coarseDomainIndex] -
         resources.domainShiftRemainderEastMeters[fineDomainIndex]) /
        coarseSpacing;
    const double relativeOffsetNorthCoarseCells =
        (resources.domainShiftRemainderNorthMeters[coarseDomainIndex] -
         resources.domainShiftRemainderNorthMeters[fineDomainIndex]) /
        coarseSpacing;

    constexpr double kBoundaryEpsilon = 1.0e-5;
    const double fineBoxMinEast = 224.0 + relativeOffsetEastCoarseCells;
    const double fineBoxMaxEast = 288.0 + relativeOffsetEastCoarseCells;
    const double fineBoxMinNorth = 224.0 + relativeOffsetNorthCoarseCells;
    const double fineBoxMaxNorth = 288.0 + relativeOffsetNorthCoarseCells;
    const std::uint32_t ringMinEast =
        static_cast<std::uint32_t>(std::floor(fineBoxMinEast + kBoundaryEpsilon) - 1.0);
    const std::uint32_t ringMaxEast =
        static_cast<std::uint32_t>(std::ceil(fineBoxMaxEast - kBoundaryEpsilon));
    const std::uint32_t ringMinNorth =
        static_cast<std::uint32_t>(std::floor(fineBoxMinNorth + kBoundaryEpsilon) - 1.0);
    const std::uint32_t ringMaxNorth =
        static_cast<std::uint32_t>(std::ceil(fineBoxMaxNorth - kBoundaryEpsilon));
    const std::uint32_t exteriorRingCellCount = 2U * ((ringMaxEast - ringMinEast) + (ringMaxNorth - ringMinNorth));

    SurfaceCouplingUniforms uniforms{};
    uniforms.fineDomainIndex = fineDomainIndex;
    uniforms.coarseDomainIndex = coarseDomainIndex;
    uniforms.couplingDirection = couplingDirection;
    uniforms.dispatchGroupCountX = couplingDirection == 1U ? 8U : exteriorRingCellCount;
    uniforms.fineReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[fineDomainIndex];
    uniforms.coarseReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[coarseDomainIndex];
    uniforms.boundaryBlendWeight = 0.45f;
    uniforms.restrictionBlendWeight = 0.35f;
    uniforms.targetDomainCellAreaSquareMeters = targetSpacing * targetSpacing;
    uniforms.relativeOffsetEastCoarseCells = static_cast<float>(relativeOffsetEastCoarseCells);
    uniforms.relativeOffsetNorthCoarseCells = static_cast<float>(relativeOffsetNorthCoarseCells);
    uniforms.scratchWriteStartOffset = scratchWriteStartOffset;
    uniforms.ringMinimumEastIndex = ringMinEast;
    uniforms.ringMaximumEastIndex = ringMaxEast;
    uniforms.ringMinimumNorthIndex = ringMinNorth;
    uniforms.ringMaximumNorthIndex = ringMaxNorth;
    return uniforms;
}

SDL_GPUComputePass* beginSurfaceCouplingPass(
    SDL_GPUCommandBuffer* commandBuffer, const GpuSimulationResources& resources
) noexcept {
    SDL_GPUStorageBufferReadWriteBinding bindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.groupFluxScratchBuffer, false},
    };
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, bindings, 2U);
    if (pass != nullptr) {
        SDL_BindGPUComputePipeline(pass, resources.surfaceFluidCouplePipeline);
        SDL_GPUBuffer* materialBuffer = resources.materialTableBuffer;
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &materialBuffer, 1U);
    }
    return pass;
}

void dispatchSurfaceCouplingPair(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceCouplingUniforms& uniforms
) noexcept {
    SDL_GPUComputePass* pass = beginSurfaceCouplingPass(commandBuffer, resources);
    if (pass == nullptr) {
        return;
    }
    const std::uint32_t dispatchGroupCountY = uniforms.couplingDirection == 0U ? 1U : 8U;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DispatchGPUCompute(pass, uniforms.dispatchGroupCountX, dispatchGroupCountY, 1U);
    SDL_EndGPUComputePass(pass);

    if (uniforms.couplingDirection == 0U) {
        dispatchCouplingReflux(commandBuffer, resources, uniforms);
    }
}

} // namespace

bool dispatchSurfaceInitializeDomains(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    double anchorThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    std::uint32_t targetSurfaceBufferIndex,
    bool uploadSpatialPatchToGpu
) noexcept {
    if (commandBuffer == nullptr || resources.gpuDevice == nullptr ||
        resources.surfaceInitializeDomainsPipeline == nullptr ||
        resources.materialTableBuffer == nullptr ||
        resources.surfacePlanetPatchBuffer == nullptr ||
        (uploadSpatialPatchToGpu && resources.surfacePlanetPatchUploadBuffer == nullptr) ||
        targetSurfaceBufferIndex >= resources.surfaceCellStateBuffers.size() ||
        resources.surfaceCellStateBuffers[targetSurfaceBufferIndex] == nullptr) {
        return false;
    }

    (void)elapsedSimulationSeconds;

    const double initMinimumEnthalpy = derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        planetConfiguration.minimumTemperatureKelvin, primaryFluidMaterial
    );
    const double effectiveFloorTemperatureKelvin =
        planetConfiguration.enableRadiativeCoolingToSpace
            ? std::min(planetConfiguration.minimumTemperatureKelvin, planetConfiguration.spaceBackgroundTemperatureKelvin)
            : planetConfiguration.minimumTemperatureKelvin;
    const double effectiveFloorEnthalpy = derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        effectiveFloorTemperatureKelvin, primaryFluidMaterial
    );
    const double maximumEnthalpy = derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        planetConfiguration.maximumTemperatureKelvin, primaryFluidMaterial
    );
    const double fallbackAnchorEnthalpy = std::clamp(
        anchorSpecificEnthalpyEquivalentKelvin, effectiveFloorEnthalpy, maximumEnthalpy
    );
    const float fallbackEnthalpyHigh = static_cast<float>(fallbackAnchorEnthalpy);
    const float fallbackEnthalpyLow = static_cast<float>(fallbackAnchorEnthalpy - static_cast<double>(fallbackEnthalpyHigh));
    const float thermodynamicMaterialIndex = static_cast<float>(
        derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::resolveThermodynamicMaterialIdentifier(primaryFluidMaterial)
        )
    );
    const float fallbackThermalDepth = static_cast<float>(
        (anchorThermalColumnDepthMeters >= 0.0) ? anchorThermalColumnDepthMeters : planetConfiguration.referenceFluidDepthMeters
    );
    const bool differentiationActive =
        planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat &&
        planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy;

    SurfaceInitializeUniforms initUniforms{};
    initUniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    initUniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };
    initUniforms.fallbackEnthalpyAndMaterial = glm::vec4{
        fallbackEnthalpyHigh, fallbackEnthalpyLow, thermodynamicMaterialIndex, fallbackThermalDepth
    };
    initUniforms.enthalpyBoundsAndScale = glm::vec4{
        static_cast<float>(initMinimumEnthalpy),
        static_cast<float>(effectiveFloorEnthalpy),
        static_cast<float>(maximumEnthalpy),
        0.0f,
    };

    std::uint32_t patchTriangleCount = 0U;
    if (planetSpatialPatch != nullptr && planetSpatialPatch->hasSpatialSamples && planetSpatialPatch->triangleCount > 0U) {
        patchTriangleCount = std::min(planetSpatialPatch->triangleCount, engine::gpu::kMaxSurfacePlanetPatchTriangles);
        if (uploadSpatialPatchToGpu) {
            const std::uint32_t patchBytes =
                patchTriangleCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfacePlanetDelaunayTriangle));
            void* mappedPatch = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer, true);
            if (mappedPatch == nullptr) {
                return false;
            }
            std::memcpy(mappedPatch, planetSpatialPatch->triangles.data(), patchBytes);
            SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer);
            SDL_GPUCopyPass* patchCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
            if (patchCopyPass == nullptr) {
                return false;
            }
            SDL_GPUTransferBufferLocation patchSource{resources.surfacePlanetPatchUploadBuffer, 0U};
            SDL_GPUBufferRegion patchDestination{resources.surfacePlanetPatchBuffer, 0U, patchBytes};
            SDL_UploadToGPUBuffer(patchCopyPass, &patchSource, &patchDestination, true);
            SDL_EndGPUCopyPass(patchCopyPass);
        }
    }
    initUniforms.planetPatchParameters = glm::vec4{
        static_cast<float>(patchTriangleCount),
        static_cast<float>(std::max(planetConfiguration.planetRadiusMeters, 1.0)),
        static_cast<float>(std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3)),
        differentiationActive ? 1.0f : 0.0f,
    };

    const engine::gpu::GpuCrustReliefParams crustReliefParams =
        engine::gpu::buildSurfaceCrustReliefParams(planetConfiguration, surfaceAnchor);
    for (std::size_t modeIndex = 0U; modeIndex < 8U; ++modeIndex) {
        initUniforms.crustReliefWaveVectorAndPhase[modeIndex] = glm::vec4{
            crustReliefParams.waveVectorAndPhase[modeIndex][0],
            crustReliefParams.waveVectorAndPhase[modeIndex][1],
            crustReliefParams.waveVectorAndPhase[modeIndex][2],
            crustReliefParams.waveVectorAndPhase[modeIndex][3],
        };
    }
    initUniforms.crustReliefAmplitudes03 = glm::vec4{
        crustReliefParams.amplitudes03[0],
        crustReliefParams.amplitudes03[1],
        crustReliefParams.amplitudes03[2],
        crustReliefParams.amplitudes03[3],
    };
    initUniforms.crustReliefAmplitudes47 = glm::vec4{
        crustReliefParams.amplitudes47[0],
        crustReliefParams.amplitudes47[1],
        crustReliefParams.amplitudes47[2],
        crustReliefParams.amplitudes47[3],
    };

    SDL_GPUStorageBufferReadWriteBinding outputBinding{
        resources.surfaceCellStateBuffers[targetSurfaceBufferIndex], false
    };
    SDL_GPUComputePass* initPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
    if (initPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(initPass, resources.surfaceInitializeDomainsPipeline);
    SDL_GPUBuffer* readOnlyInputs[2] = {resources.materialTableBuffer, resources.surfacePlanetPatchBuffer};
    SDL_BindGPUComputeStorageBuffers(initPass, 0U, readOnlyInputs, 2U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &initUniforms, static_cast<std::uint32_t>(sizeof(initUniforms)));
    SDL_DispatchGPUCompute(initPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
    SDL_EndGPUComputePass(initPass);
    return true;
}

bool initializeSurfaceDomainsAndResetLedgerOnGpu(
    const GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    double anchorThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    bool waitForCompletion
) noexcept {
    SDL_GPUBuffer* activeLedgerBuffer = activeDomainBoundaryLedgerBuffer(resources);
    SDL_GPUBuffer* activeAnchorInteriorBuffer = activeSurfaceAnchorInteriorBuffer(resources);
    if (resources.gpuDevice == nullptr ||
        activeLedgerBuffer == nullptr ||
        resources.ledgerUploadStagingBuffer == nullptr ||
        activeAnchorInteriorBuffer == nullptr ||
        resources.surfaceAnchorInteriorUploadBuffer == nullptr) {
        return false;
    }
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};
    const std::uint32_t ledgerBytes =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    const std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));

    void* mappedLedger = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.ledgerUploadStagingBuffer, true);
    if (mappedLedger == nullptr) {
        return false;
    }
    std::memcpy(mappedLedger, zeroLedger.data(), ledgerBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.ledgerUploadStagingBuffer);

    void* mappedInterior =
        SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer, true);
    if (mappedInterior == nullptr) {
        return false;
    }
    std::memcpy(mappedInterior, &anchorInteriorColumn, anchorInteriorBytes);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUTransferBufferLocation ledgerSource{resources.ledgerUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion ledgerDestination{activeLedgerBuffer, 0U, ledgerBytes};
    // Disable destination cycling so cancelling a failed initialization command buffer never
    // discards the departing region's backing GPU ledger or anchor-interior buffer handles (#107).
    SDL_UploadToGPUBuffer(copyPass, &ledgerSource, &ledgerDestination, false);

    SDL_GPUTransferBufferLocation interiorSource{resources.surfaceAnchorInteriorUploadBuffer, 0U};
    SDL_GPUBufferRegion interiorDestination{activeAnchorInteriorBuffer, 0U, anchorInteriorBytes};
    SDL_UploadToGPUBuffer(copyPass, &interiorSource, &interiorDestination, false);
    SDL_EndGPUCopyPass(copyPass);

    if (!dispatchSurfaceInitializeDomains(
            commandBuffer,
            resources,
            planetConfiguration,
            anchorSpecificEnthalpyEquivalentKelvin,
            primaryFluidMaterial,
            surfaceAnchor,
            elapsedSimulationSeconds,
            anchorThermalColumnDepthMeters,
            planetSpatialPatch,
            resources.activeSurfaceBufferIndex,
            true
        )) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }

    if (waitForCompletion) {
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        return true;
    }
    return SDL_SubmitGPUCommandBuffer(commandBuffer);
}

void dispatchTwoWaySurfaceCoupling(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources
) noexcept {
    const derivean::simulation::pipeline::CompiledSimulationGraph& surfaceStepGraph =
        resources.executionPlan.surfaceStepGraph;
    if (!surfaceStepGraph.isValid ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceTwoWayCoupling
        ) ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingThermodynamicEquilibration
        ) ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingReflux
        ) ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration
        )) {
        return;
    }

    if (!prepareSurfaceBufferWrites(commandBuffer, resources, {.surfaceCells = true, .boundaryLedger = true})) {
        return;
    }
    SDL_GPUComputePass* momentumPass = beginSurfaceCouplingPass(commandBuffer, resources);
    if (momentumPass == nullptr) {
        return;
    }
    // The central coarse reservoirs are disjoint from the outer halos written when those levels
    // are the fine side of the previous pair. Their summaries can share a pass before the V-cycle.
    for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
        const auto uniforms = buildSurfaceCouplingUniforms(
            resources, fineDomain, fineDomain + 1U, kSummarizeExteriorMomentum, 0U
        );
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(momentumPass, 1U, 1U, 1U);
    }
    SDL_EndGPUComputePass(momentumPass);

    for (std::uint32_t offset = engine::gpu::gpuSurfaceDomainCount - 1U; offset > 0U; --offset) {
        const auto uniforms = buildSurfaceCouplingUniforms(resources, offset - 1U, offset, 0U, 0U);
        dispatchSurfaceCouplingPair(commandBuffer, resources, uniforms);
    }
    // Each restriction pair writes its 64 group totals into a disjoint [fineDomain * 64, (fineDomain + 1) * 64)
    // slice of groupFluxScratchBuffer so all three coarse ledger reductions share one compute pass (#130).
    constexpr std::uint32_t kRestrictionGroupsPerDomain = 64U;
    for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
        const auto uniforms = buildSurfaceCouplingUniforms(
            resources, fineDomain, fineDomain + 1U, 1U, fineDomain * kRestrictionGroupsPerDomain
        );
        dispatchSurfaceCouplingPair(commandBuffer, resources, uniforms);
    }
    SDL_GPUBuffer* activeLedgerBuffer = activeDomainBoundaryLedgerBuffer(resources);
    if (resources.surfaceLedgerAccumulatePipeline != nullptr &&
        activeLedgerBuffer != nullptr &&
        resources.groupFluxScratchBuffer != nullptr) {
        SDL_GPUStorageBufferReadWriteBinding ledgerBinding{activeLedgerBuffer, false};
        SDL_GPUComputePass* accumulatePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &ledgerBinding, 1U);
        if (accumulatePass != nullptr) {
            SDL_BindGPUComputePipeline(accumulatePass, resources.surfaceLedgerAccumulatePipeline);
            SDL_GPUBuffer* scratchInput = resources.groupFluxScratchBuffer;
            SDL_BindGPUComputeStorageBuffers(accumulatePass, 0U, &scratchInput, 1U);
            for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
                SurfaceLedgerAccumulateUniforms accumulateUniforms{};
                accumulateUniforms.targetDomainIndex = fineDomain + 1U;
                accumulateUniforms.scratchStartOffset = fineDomain * kRestrictionGroupsPerDomain;
                accumulateUniforms.scratchEntryCount = kRestrictionGroupsPerDomain;
                SDL_PushGPUComputeUniformData(commandBuffer, 0U, &accumulateUniforms, sizeof(accumulateUniforms));
                SDL_DispatchGPUCompute(accumulatePass, 1U, 1U, 1U);
            }
            SDL_EndGPUComputePass(accumulatePass);
        }
    }
}

namespace {

std::uint64_t dispatchValidatedSurfaceContinuumAndCouplingPasses(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    const derivean::simulation::pipeline::CompiledSimulationGraph& surfaceStepGraph =
        resources.executionPlan.surfaceStepGraph;
    if (!surfaceStepGraph.isValid) {
        return 0ULL;
    }

    bool continuumStepActive = false;
    bool continuumEquilibrationActive = false;
    bool coriolisRotationActive = false;
    bool rheologyDragActive = false;
    bool twoWayCouplingActive = false;
    bool couplingEquilibrationActive = false;
    bool couplingRefluxActive = false;
    bool refluxEquilibrationActive = false;
    std::uint64_t executedPassMask = 0ULL;

    for (std::size_t passIndex = 0U; passIndex < surfaceStepGraph.orderedPasses.size(); ++passIndex) {
        if (surfaceStepGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            surfaceStepGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceContinuumStep:
                continuumStepActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceThermodynamicEquilibration:
                continuumEquilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCoriolisRotation:
                coriolisRotationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRheologyDrag:
                rheologyDragActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceTwoWayCoupling:
                twoWayCouplingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingThermodynamicEquilibration:
                couplingEquilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingReflux:
                couplingRefluxActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration:
                refluxEquilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            default:
                break;
        }
    }

    if (!continuumStepActive || !continuumEquilibrationActive || !rheologyDragActive ||
        !twoWayCouplingActive || !couplingEquilibrationActive ||
        !couplingRefluxActive || !refluxEquilibrationActive) {
        return 0ULL;
    }

    // Domain 1 (dx = 1.0 m, h = 16 m, c = 12.53 m/s) requires dt <= 0.024 s for 2D explicit Rusanov CFL <= 0.30.
    // Subdivide coarse passes whenever frame delta exceeds 0.024 s (e.g. <= 40 FPS), keeping 60 FPS single-pass.
    const std::uint32_t coarseSubstepCount =
        std::clamp(static_cast<std::uint32_t>(std::ceil(stepDeltaSeconds / 0.024)), 1U, 4U);
    const double perCoarseDeltaSeconds = stepDeltaSeconds / static_cast<double>(coarseSubstepCount);

    std::uint32_t domainZeroSubsteps =
        std::clamp(static_cast<std::uint32_t>(std::ceil(perCoarseDeltaSeconds / 0.0048)), 1U, 11U);
    if ((domainZeroSubsteps & 1U) == 0U) {
        domainZeroSubsteps += 1U;
    }
    const float domainZeroDeltaSeconds =
        static_cast<float>(perCoarseDeltaSeconds / static_cast<double>(domainZeroSubsteps));
    const float coarseDomainDeltaSeconds = static_cast<float>(perCoarseDeltaSeconds);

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
    const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
    const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        orbitConfiguration, startElapsedSeconds + 0.5 * stepDeltaSeconds
    );
    const float localCoriolisParameterF =
        coriolisRotationActive
            ? static_cast<float>(
                  2.0 * midAstronomy.spinAngularVelocityRadiansPerSecond *
                  surfaceAnchor.anchorDirection.coordinateY
              )
            : 0.0f;

    stepUniforms.physicsParameters = glm::vec4{
        static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared),
        static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient),
        localCoriolisParameterF,
        0.0f,
    };

    auto dispatchContinuumPass = [&](SDL_GPUComputePipeline* pipeline,
                                     std::uint32_t groupCountX,
                                     std::uint32_t groupCountY,
                                     std::uint32_t dispatchDomainCount) noexcept {
        const std::uint32_t nextSurfaceIndex = selectWritableSurfaceBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding outputBinding{resources.surfaceCellStateBuffers[nextSurfaceIndex], false};
        SDL_GPUComputePass* stepPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
        SDL_BindGPUComputePipeline(stepPass, pipeline);
        SDL_GPUBuffer* readOnlyBuffers[2] = {
            resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
            resources.materialTableBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(stepPass, 0U, readOnlyBuffers, 2U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(stepPass, groupCountX, groupCountY, dispatchDomainCount);
        SDL_EndGPUComputePass(stepPass);
        resources.activeSurfaceBufferIndex = nextSurfaceIndex;
    };

    // Dual-substep Domain 0 passes always execute in pairs (4 substeps = 2 buffer flips) so Domain 0
    // returns to the exact same ping-pong buffer as Domains 1..3 updated in substep 0 (#130).
    constexpr std::uint32_t kDualSubstepOutputTileDimension = 12U;
    constexpr std::uint32_t kDualSubstepGroupCount =
        (engine::gpu::gpuSurfaceDomainDimension + kDualSubstepOutputTileDimension - 1U) /
        kDualSubstepOutputTileDimension;

    for (std::uint32_t coarsePass = 0U; coarsePass < coarseSubstepCount; ++coarsePass) {
        dispatchContinuumPass(resources.surfaceFluidStepPipeline, 32U, 32U, engine::gpu::gpuSurfaceDomainCount);
        std::uint32_t remainingDomainZeroSubsteps = domainZeroSubsteps - 1U;
        while (remainingDomainZeroSubsteps >= 4U && resources.surfaceFluidStepDualPipeline != nullptr) {
            dispatchContinuumPass(
                resources.surfaceFluidStepDualPipeline, kDualSubstepGroupCount, kDualSubstepGroupCount, 1U
            );
            dispatchContinuumPass(
                resources.surfaceFluidStepDualPipeline, kDualSubstepGroupCount, kDualSubstepGroupCount, 1U
            );
            remainingDomainZeroSubsteps -= 4U;
        }
        while (remainingDomainZeroSubsteps > 0U) {
            dispatchContinuumPass(resources.surfaceFluidStepPipeline, 32U, 32U, 1U);
            remainingDomainZeroSubsteps -= 1U;
        }
    }

    dispatchTwoWaySurfaceCoupling(commandBuffer, resources);
    return executedPassMask;
}

} // namespace

void dispatchSurfacePhysicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    if (stepDeltaSeconds <= 0.0 ||
        !synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return;
    }
    const std::uint64_t executedMask = dispatchValidatedSurfaceContinuumAndCouplingPasses(
        commandBuffer,
        resources,
        worldState,
        surfaceAnchor,
        startElapsedSeconds,
        stepDeltaSeconds
    );
    if (executedMask != 0ULL) {
        resources.executionDispatchTrace.lastSurfaceStepPassMask = executedMask;
    }
}

void dispatchSurfaceStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept {
    if (stepDeltaSeconds <= 0.0 ||
        !synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return;
    }
    // The continuum pass produces a new surface slot. The ledger and anchor pass mutate their inputs.
    const bool advancesAnchorInterior = resources.executionPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
        derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceAnchorInteriorStep
    );
    if (!prepareSurfaceBufferWrites(commandBuffer, resources, {
            .boundaryLedger = true,
            .anchorInterior = advancesAnchorInterior,
        })) {
        return;
    }
    const double startElapsedSeconds = derivean::simulation::time::toTotalSeconds(startElapsedClock);
    const std::uint64_t continuumAndCouplingMask = dispatchValidatedSurfaceContinuumAndCouplingPasses(
        commandBuffer,
        resources,
        worldState,
        surfaceAnchor,
        startElapsedSeconds,
        stepDeltaSeconds
    );
    if (continuumAndCouplingMask == 0ULL) {
        return;
    }
    const std::uint64_t thermalMask = dispatchSurfaceRadiativeCoolingPassWithClock(
        commandBuffer,
        resources,
        worldState,
        surfaceAnchor,
        startElapsedClock,
        stepDeltaSeconds,
        &resources.executionPlan.surfaceStepGraph
    );
    resources.executionDispatchTrace.lastSurfaceStepPassMask = continuumAndCouplingMask | thermalMask;
}

bool prepareSurfaceShiftOnScratchBuffers(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double fallbackSpecificEnthalpyEquivalentKelvin,
    double fallbackThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    const engine::gpu::GpuCrustReliefParams* crustReliefParams,
    const SurfaceAnchorInteriorColumn* targetAnchorInteriorColumn,
    PreparedSurfaceShiftTransaction& outputPreparedTransaction,
    double fallbackFloorTemperatureKelvin
) noexcept {
    outputPreparedTransaction = PreparedSurfaceShiftTransaction{};

    const bool hasSpatialPatch = (planetSpatialPatch != nullptr && planetSpatialPatch->hasSpatialSamples);
    const std::uint32_t clampedPatchTriangleCount = hasSpatialPatch
        ? std::min(planetSpatialPatch->triangleCount, engine::gpu::kMaxSurfacePlanetPatchTriangles)
        : 0U;
    const std::uint32_t patchByteCount =
        clampedPatchTriangleCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfacePlanetDelaunayTriangle));

    const std::uint32_t nextSurfaceIndex = selectWritableSurfaceBufferIndex(resources);
    const std::uint32_t nextBoundaryLedgerBufferIndex = selectWritableDomainBoundaryLedgerBufferIndex(resources);
    const std::uint32_t nextAnchorInteriorBufferIndex = selectWritableSurfaceAnchorInteriorBufferIndex(resources);
    if (commandBuffer == nullptr || resources.gpuDevice == nullptr ||
        resources.surfaceFluidShiftPipeline == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceCellStateBuffers[nextSurfaceIndex] == nullptr ||
        resources.groupFluxScratchBuffer == nullptr ||
        resources.materialTableBuffer == nullptr ||
        resources.surfacePlanetPatchBuffer == nullptr ||
        activeDomainBoundaryLedgerBuffer(resources) == nullptr ||
        resources.domainBoundaryLedgerBuffers[nextBoundaryLedgerBufferIndex] == nullptr ||
        resources.domainBoundaryLedgerScratchBuffer == nullptr ||
        resources.surfaceLedgerAccumulatePipeline == nullptr) {
        return false;
    }
    if (hasSpatialPatch &&
        (resources.surfacePlanetPatchUploadBuffer == nullptr || patchByteCount == 0U)) {
        return false;
    }
    if (targetAnchorInteriorColumn != nullptr &&
        (activeSurfaceAnchorInteriorBuffer(resources) == nullptr ||
         resources.surfaceAnchorInteriorBuffers[nextAnchorInteriorBufferIndex] == nullptr ||
         resources.surfaceAnchorInteriorUploadBuffer == nullptr)) {
        return false;
    }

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

    std::array<double, engine::gpu::gpuSurfaceDomainCount> updatedRemainderEastMeters =
        resources.domainShiftRemainderEastMeters;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> updatedRemainderNorthMeters =
        resources.domainShiftRemainderNorthMeters;
    bool anyDomainShifted = false;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        shiftUniforms.preShiftRemainderEastMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(updatedRemainderEastMeters[domainIndex]);
        shiftUniforms.preShiftRemainderNorthMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(updatedRemainderNorthMeters[domainIndex]);

        updatedRemainderEastMeters[domainIndex] += shiftDeltaEastMeters;
        updatedRemainderNorthMeters[domainIndex] += shiftDeltaNorthMeters;
        const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const std::int32_t shiftEast =
            static_cast<std::int32_t>(std::llround(updatedRemainderEastMeters[domainIndex] / spacing));
        const std::int32_t shiftNorth =
            static_cast<std::int32_t>(std::llround(updatedRemainderNorthMeters[domainIndex] / spacing));
        updatedRemainderEastMeters[domainIndex] -= static_cast<double>(shiftEast) * spacing;
        updatedRemainderNorthMeters[domainIndex] -= static_cast<double>(shiftNorth) * spacing;
        shiftUniforms.shiftColumnsEastPerDomain[static_cast<int>(domainIndex)] = shiftEast;
        shiftUniforms.shiftColumnsNorthPerDomain[static_cast<int>(domainIndex)] = shiftNorth;
        shiftUniforms.postShiftRemainderEastMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(updatedRemainderEastMeters[domainIndex]);
        shiftUniforms.postShiftRemainderNorthMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(updatedRemainderNorthMeters[domainIndex]);
        anyDomainShifted = anyDomainShifted || (shiftEast != 0 || shiftNorth != 0);
    }

    if (!anyDomainShifted) {
        if (targetAnchorInteriorColumn != nullptr) {
            void* mappedInteriorPointer =
                SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer, true);
            if (mappedInteriorPointer == nullptr) {
                return false;
            }
            std::memcpy(mappedInteriorPointer, targetAnchorInteriorColumn, sizeof(SurfaceAnchorInteriorColumn));
            SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer);
        }
        outputPreparedTransaction.isValid = true;
        outputPreparedTransaction.hasSurfaceDomainShift = false;
        outputPreparedTransaction.hasTargetAnchorInteriorColumn = (targetAnchorInteriorColumn != nullptr);
        outputPreparedTransaction.nextSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
        outputPreparedTransaction.updatedRemainderEastMeters = updatedRemainderEastMeters;
        outputPreparedTransaction.updatedRemainderNorthMeters = updatedRemainderNorthMeters;
        return true;
    }

    // Stage all mandatory transfer payloads before encoding any GPU pass so any staging map failure
    // leaves every GPU destination buffer and host remainder untouched (#111).
    if (hasSpatialPatch) {
        void* mappedPatchPointer =
            SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer, true);
        if (mappedPatchPointer == nullptr) {
            return false;
        }
        std::memcpy(mappedPatchPointer, planetSpatialPatch->triangles.data(), patchByteCount);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer);
        shiftUniforms.planetPatchParameters = glm::vec4{
            static_cast<float>(clampedPatchTriangleCount),
            static_cast<float>(planetSpatialPatch->planetRadiusMeters),
            static_cast<float>(planetSpatialPatch->referenceFluidDepthMeters),
            0.0f,
        };
    }

    if (targetAnchorInteriorColumn != nullptr) {
        void* mappedInteriorPointer =
            SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer, true);
        if (mappedInteriorPointer == nullptr) {
            return false;
        }
        std::memcpy(mappedInteriorPointer, targetAnchorInteriorColumn, sizeof(SurfaceAnchorInteriorColumn));
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer);
    }

    // Prepare transient inputs and seed the scratch ledger from the live ledger inside one copy pass.
    // Neither live surface cells, live boundary ledger, nor live anchor interior column is written here (#111).
    constexpr std::uint32_t ledgerByteCount =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
    SDL_GPUCopyPass* preparationCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (preparationCopyPass == nullptr) {
        return false;
    }
    if (hasSpatialPatch) {
        SDL_GPUTransferBufferLocation patchTransferSource{resources.surfacePlanetPatchUploadBuffer, 0U};
        SDL_GPUBufferRegion patchBufferDestination{resources.surfacePlanetPatchBuffer, 0U, patchByteCount};
        SDL_UploadToGPUBuffer(preparationCopyPass, &patchTransferSource, &patchBufferDestination, false);
    }
    SDL_GPUBufferLocation ledgerSourceLocation{activeDomainBoundaryLedgerBuffer(resources), 0U};
    SDL_GPUBufferLocation ledgerScratchDestinationLocation{resources.domainBoundaryLedgerScratchBuffer, 0U};
    SDL_CopyGPUBufferToBuffer(
        preparationCopyPass, &ledgerSourceLocation, &ledgerScratchDestinationLocation, ledgerByteCount, false
    );
    SDL_EndGPUCopyPass(preparationCopyPass);

    if (crustReliefParams != nullptr) {
        for (std::size_t modeIndex = 0U; modeIndex < engine::gpu::kGpuCrustReliefModeCount; ++modeIndex) {
            const auto& waveVectorAndPhase = crustReliefParams->waveVectorAndPhase[modeIndex];
            shiftUniforms.crustReliefWaveVectorAndPhase[modeIndex] = glm::vec4{
                waveVectorAndPhase[0], waveVectorAndPhase[1], waveVectorAndPhase[2], waveVectorAndPhase[3]
            };
        }
        shiftUniforms.crustReliefAmplitudes03 = glm::vec4{
            crustReliefParams->amplitudes03[0],
            crustReliefParams->amplitudes03[1],
            crustReliefParams->amplitudes03[2],
            crustReliefParams->amplitudes03[3],
        };
        shiftUniforms.crustReliefAmplitudes47 = glm::vec4{
            crustReliefParams->amplitudes47[0],
            crustReliefParams->amplitudes47[1],
            crustReliefParams->amplitudes47[2],
            crustReliefParams->amplitudes47[3],
        };
    }

    const std::uint32_t fallbackMaterialSlot = static_cast<std::uint32_t>(
        std::clamp(std::lround(static_cast<double>(planetFallbackState.z)), 0L, 127L)
    );
    // Nearby landings and historical shifts can supply the visible slot. Match the retained parent
    // slot used by phase equilibrium when reconstructing a newly exposed child column.
    const auto fallbackMaterial = derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
        derivean::simulation::material::decodeGpuMaterialTableIndex(fallbackMaterialSlot)
    );
    // Carry full FP64 fallback specific enthalpy split into 48-bit (hi, lo) so newly exposed Domain 3 cells
    // retain sub-ULP radiative cooling without FP32 rounding collapse (#78, #86).
    const double fallbackSpecificEnthalpy = fallbackSpecificEnthalpyEquivalentKelvin;
    const float fallbackSpecificEnthalpyHigh = static_cast<float>(fallbackSpecificEnthalpy);
    const float fallbackSpecificEnthalpyLow = static_cast<float>(
        fallbackSpecificEnthalpy - static_cast<double>(fallbackSpecificEnthalpyHigh)
    );
    const auto fallbackEquilibrium =
        derivean::simulation::material::equilibratePhaseFromEnthalpy(fallbackSpecificEnthalpy, fallbackMaterial);

    shiftUniforms.planetFallbackState = glm::vec4{
        planetFallbackState.x,
        static_cast<float>(fallbackEquilibrium.temperatureKelvin),
        static_cast<float>(
            derivean::simulation::material::computeGpuMaterialTableIndex(fallbackEquilibrium.effectiveMaterialIdentifier)
        ),
        planetFallbackState.w,
    };
    shiftUniforms.planetFallbackThermodynamics = glm::vec4{
        fallbackSpecificEnthalpyHigh,
        static_cast<float>(fallbackEquilibrium.solidFraction),
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(fallbackMaterial)),
        static_cast<float>(fallbackThermalColumnDepthMeters),
    };
    const double fallbackFloorSpecificEnthalpy =
        (fallbackFloorTemperatureKelvin > 0.0)
            ? derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(
                  fallbackFloorTemperatureKelvin, fallbackMaterial
              )
            : 0.0;
    shiftUniforms.planetFallbackPrecision = glm::vec4{
        fallbackSpecificEnthalpyLow,
        static_cast<float>(fallbackFloorSpecificEnthalpy),
        0.0f,
        0.0f,
    };
    SDL_GPUStorageBufferReadWriteBinding outputBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[nextSurfaceIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.groupFluxScratchBuffer, false},
    };
    SDL_GPUComputePass* shiftPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputBindings, 2U);
    if (shiftPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(shiftPass, resources.surfaceFluidShiftPipeline);
    SDL_GPUBuffer* readOnlyBuffers[3] = {
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.materialTableBuffer,
        resources.surfacePlanetPatchBuffer,
    };
    SDL_BindGPUComputeStorageBuffers(shiftPass, 0U, readOnlyBuffers, 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &shiftUniforms, sizeof(shiftUniforms));
    SDL_DispatchGPUCompute(shiftPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
    SDL_EndGPUComputePass(shiftPass);

    // Accumulate all 4 domains into domainBoundaryLedgerScratchBuffer in one compute pass rather than
    // mutating the live ledger so any compute-pass or late commit copy-pass failure leaves
    // domainBoundaryLedgerBuffer untouched even if the enclosing frame command buffer is still submitted (#111).
    if (!dispatchAllDomainLedgerAccumulation(
            commandBuffer, resources, resources.domainBoundaryLedgerScratchBuffer
        )) {
        return false;
    }

    outputPreparedTransaction.isValid = true;
    outputPreparedTransaction.hasSurfaceDomainShift = true;
    outputPreparedTransaction.hasTargetAnchorInteriorColumn = (targetAnchorInteriorColumn != nullptr);
    outputPreparedTransaction.nextSurfaceBufferIndex = nextSurfaceIndex;
    outputPreparedTransaction.updatedRemainderEastMeters = updatedRemainderEastMeters;
    outputPreparedTransaction.updatedRemainderNorthMeters = updatedRemainderNorthMeters;
    return true;
}

bool commitPreparedSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const PreparedSurfaceShiftTransaction& preparedTransaction
) noexcept {
    if (!preparedTransaction.isValid) {
        return false;
    }
    if (!preparedTransaction.hasSurfaceDomainShift &&
        !preparedTransaction.hasTargetAnchorInteriorColumn) {
        resources.domainShiftRemainderEastMeters = preparedTransaction.updatedRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = preparedTransaction.updatedRemainderNorthMeters;
        return true;
    }
    if (commandBuffer == nullptr) {
        return false;
    }
    const std::uint32_t nextBoundaryLedgerBufferIndex =
        selectWritableDomainBoundaryLedgerBufferIndex(resources);
    const std::uint32_t nextAnchorInteriorBufferIndex =
        selectWritableSurfaceAnchorInteriorBufferIndex(resources);
    if (preparedTransaction.hasSurfaceDomainShift &&
        (resources.domainBoundaryLedgerBuffers[nextBoundaryLedgerBufferIndex] == nullptr ||
         resources.domainBoundaryLedgerScratchBuffer == nullptr)) {
        return false;
    }
    if (preparedTransaction.hasTargetAnchorInteriorColumn &&
        (resources.surfaceAnchorInteriorBuffers[nextAnchorInteriorBufferIndex] == nullptr ||
         resources.surfaceAnchorInteriorUploadBuffer == nullptr)) {
        return false;
    }

    // Commit both the boundary ledger and target anchor interior column onto inactive ping-pong slots
    // inside ONE SINGLE final copy pass with cycle = false. If opening this copy pass fails, zero live
    // GPU buffers or host indices are mutated; if the command buffer is cancelled or fails to report a
    // fence after execution, rolling back indices leaves committed GPU buffers untouched (#111, #134).
    SDL_GPUCopyPass* commitCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (commitCopyPass == nullptr) {
        return false;
    }
    if (preparedTransaction.hasSurfaceDomainShift) {
        constexpr std::uint32_t ledgerByteCount =
            engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
        SDL_GPUBufferLocation ledgerScratchSourceLocation{resources.domainBoundaryLedgerScratchBuffer, 0U};
        SDL_GPUBufferLocation ledgerLiveDestinationLocation{
            resources.domainBoundaryLedgerBuffers[nextBoundaryLedgerBufferIndex], 0U
        };
        SDL_CopyGPUBufferToBuffer(
            commitCopyPass, &ledgerScratchSourceLocation, &ledgerLiveDestinationLocation, ledgerByteCount, false
        );
    }
    if (preparedTransaction.hasTargetAnchorInteriorColumn) {
        SDL_GPUTransferBufferLocation interiorTransferSource{resources.surfaceAnchorInteriorUploadBuffer, 0U};
        SDL_GPUBufferRegion interiorBufferDestination{
            resources.surfaceAnchorInteriorBuffers[nextAnchorInteriorBufferIndex],
            0U,
            static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn)),
        };
        SDL_UploadToGPUBuffer(commitCopyPass, &interiorTransferSource, &interiorBufferDestination, false);
    }
    SDL_EndGPUCopyPass(commitCopyPass);

    resources.domainShiftRemainderEastMeters = preparedTransaction.updatedRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = preparedTransaction.updatedRemainderNorthMeters;
    if (preparedTransaction.hasSurfaceDomainShift) {
        resources.activeSurfaceBufferIndex = preparedTransaction.nextSurfaceBufferIndex;
        resources.activeDomainBoundaryLedgerBufferIndex = nextBoundaryLedgerBufferIndex;
    }
    if (preparedTransaction.hasTargetAnchorInteriorColumn) {
        resources.activeSurfaceAnchorInteriorBufferIndex = nextAnchorInteriorBufferIndex;
    }
    return true;
}

bool dispatchSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double fallbackSpecificEnthalpyEquivalentKelvin,
    double fallbackThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    const engine::gpu::GpuCrustReliefParams* crustReliefParams,
    const SurfaceAnchorInteriorColumn* targetAnchorInteriorColumn,
    double fallbackFloorTemperatureKelvin
) noexcept {
    PreparedSurfaceShiftTransaction preparedTransaction{};
    if (!prepareSurfaceShiftOnScratchBuffers(
            commandBuffer,
            resources,
            shiftDeltaEastMeters,
            shiftDeltaNorthMeters,
            planetFallbackState,
            fallbackSpecificEnthalpyEquivalentKelvin,
            fallbackThermalColumnDepthMeters,
            planetSpatialPatch,
            crustReliefParams,
            targetAnchorInteriorColumn,
            preparedTransaction,
            fallbackFloorTemperatureKelvin
        )) {
        return false;
    }
    return commitPreparedSurfaceShift(commandBuffer, resources, preparedTransaction);
}

bool publishAuthoritativeGpuOriginFootProbe(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool resetCameraHorizontalAndPitch
) noexcept {
    if (resources.gpuDevice == nullptr ||
        resources.surfaceProbePipeline == nullptr ||
        resources.probeOutputBuffer == nullptr ||
        resources.materialTableBuffer == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex] == nullptr ||
        resources.probeHorizonSeamPatchBuffer == nullptr) {
        return false;
    }

    constexpr auto probeSlotCount = static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount);
    std::uint32_t probeSlot = probeSlotCount;
    for (std::uint32_t offset = 0U; offset < probeSlotCount; ++offset) {
        const auto candidateSlot = (resources.nextProbeBufferIndex + offset) % probeSlotCount;
        const bool hasRecordedDownload =
            resources.lastDispatchedIncludedProbe && candidateSlot == resources.lastDispatchedProbeSlot;
        if (!hasRecordedDownload && resources.probeFences[candidateSlot] == nullptr &&
            resources.probeDownloadBuffers[candidateSlot] != nullptr) {
            probeSlot = candidateSlot;
            break;
        }
    }
    if (probeSlot == probeSlotCount) {
        // Leave readback retirement to the frame harvest so a failed origin probe cannot discard an unread sample.
        return false;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }

    const glm::vec3 savedCameraPositionMeters = worldState.cameraState.surfacePositionMeters;
    const float probeEastMeters = resetCameraHorizontalAndPitch ? 0.0f : savedCameraPositionMeters.x;
    const float probeNorthMeters = resetCameraHorizontalAndPitch ? 0.0f : -savedCameraPositionMeters.z;
    // The probe dispatch also takes the collision patch center from the camera position.
    worldState.cameraState.surfacePositionMeters.x = probeEastMeters;
    worldState.cameraState.surfacePositionMeters.z = -probeNorthMeters;

    const bool dispatched = dispatchSurfaceRaymarchProbe(
        commandBuffer,
        resources,
        worldState,
        glm::vec3{probeEastMeters, 1000.0f, -probeNorthMeters},
        glm::vec3{0.0f, -1.0f, 0.0f}
    );

    worldState.cameraState.surfacePositionMeters = savedCameraPositionMeters;

    SDL_GPUCopyPass* copyPass = dispatched ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        resolveProbeHorizonSeamSubmission(resources, commandBuffer, false);
        return false;
    }
    SDL_GPUBufferRegion probeSource{
        resources.probeOutputBuffer,
        0U,
        static_cast<std::uint32_t>(engine::gpu::kGpuSurfaceProbeGpuByteSize)
    };
    SDL_GPUTransferBufferLocation probeDestination{resources.probeDownloadBuffers[probeSlot], 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &probeSource, &probeDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    resolveProbeHorizonSeamSubmission(resources, commandBuffer, fence != nullptr);
    if (fence == nullptr) {
        return false;
    }
    const bool probeReady = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    if (!probeReady) {
        return false;
    }

    void* mappedProbe = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.probeDownloadBuffers[probeSlot], false);
    if (mappedProbe == nullptr) {
        return false;
    }
    engine::gpu::GpuSurfaceProbeResult probeResult{};
    const bool decoded = engine::gpu::decodeGpuSurfaceProbeReadback(mappedProbe, probeResult);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.probeDownloadBuffers[probeSlot]);
    if (!decoded || (resetCameraHorizontalAndPitch &&
        (!(probeResult.patchValidFlag > 0.5f) || !std::isfinite(probeResult.playerFootSurfaceHeightMeters)))) {
        return false;
    }

    // Origin-foot probes trace a vertical nadir ray strictly for foot elevation and 32x32 collision patches;
    // clear crosshair hit fields so neither HUD nor Shift+Click teleport treats the nadir ray as a crosshair sample (#112 P2).
    probeResult.hitFoundFlag = 0.0f;
    probeResult.hitEastMeters = 0.0f;
    probeResult.hitNorthMeters = 0.0f;
    probeResult.hitSurfaceHeightMeters = 0.0f;
    probeResult.fluidDepthMeters = 0.0f;
    probeResult.temperatureKelvin = 0.0f;
    probeResult.velocityEastMetersPerSecond = 0.0f;
    probeResult.velocityNorthMetersPerSecond = 0.0f;
    probeResult.depthRateMetersPerSecond = 0.0f;
    probeResult.temperatureRateKelvinPerSecond = 0.0f;
    probeResult.hitDomainIndex = 0.0f;
    probeResult.bedrockElevationMeters = 0.0f;
    probeResult.gpuMaterialIndex = 0.0f;
    probeResult.solidFraction = 0.0f;
    probeResult.poreMoistureFraction = 0.0f;
    probeResult.hitViscosityPascalSeconds = 0.0f;
    probeResult.hasRayMetadata = false;
    probeResult.hasCrosshairRaySample = false;
    probeResult.probeAnchorGeneration = worldState.surfaceAnchorGeneration;
    probeResult.domain3RemainderEastMeters = static_cast<float>(resources.domainShiftRemainderEastMeters[3U]);
    probeResult.domain3RemainderNorthMeters = static_cast<float>(resources.domainShiftRemainderNorthMeters[3U]);

    resources.latestProbeResult = probeResult;
    resources.publishedProbeSequence = resources.nextProbeSequence++;
    resources.nextProbeBufferIndex = (probeSlot + 1U) % probeSlotCount;
    worldState.latestSurfaceProbeResult = resources.latestProbeResult;

    const float targetEyeY =
        probeResult.playerFootSurfaceHeightMeters + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    if (resetCameraHorizontalAndPitch) {
        worldState.cameraState.surfacePitchRadians = -0.14f;
        worldState.cameraState.surfacePositionMeters = glm::vec3{0.0f, targetEyeY, 0.0f};
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = engine::player::hasPlayerSupportAtLandingHeight(probeResult);
        worldState.playerLocomotion.isIntentionallySubmerged = false;
    } else if (worldState.cameraState.isWalkModeEnabled ||
               worldState.cameraState.surfacePositionMeters.y < targetEyeY) {
        worldState.cameraState.surfacePositionMeters.y = targetEyeY;
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = true;
    }
    return true;
}

namespace {

std::optional<std::uint32_t> recordProbeHorizonSeamPatch(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer,
    const engine::world::SimulationWorldState& worldState
) noexcept {
    const auto& planetGrid = worldState.planetGrid;
    if (planetGrid.totalCellCount == 0U) {
        return 0U;
    }
    const auto& surfaceAnchor = worldState.surfaceAnchor;
    const glm::vec3 anchorUp{
        static_cast<float>(surfaceAnchor.upAxis.coordinateX),
        static_cast<float>(surfaceAnchor.upAxis.coordinateY),
        static_cast<float>(surfaceAnchor.upAxis.coordinateZ),
    };
    const glm::vec3 anchorEast{
        static_cast<float>(surfaceAnchor.eastAxis.coordinateX),
        static_cast<float>(surfaceAnchor.eastAxis.coordinateY),
        static_cast<float>(surfaceAnchor.eastAxis.coordinateZ),
    };
    auto& cache = resources.probeHorizonSeamPatchCache;
    const bool uploadIsVisible =
        cache.recordingCommandBuffer == nullptr || cache.recordingCommandBuffer == commandBuffer;
    if (uploadIsVisible && cache.triangleCount != 0U && cache.planetCellCount == planetGrid.totalCellCount &&
        glm::length(anchorUp - cache.anchorUp) <= 1.0e-7f &&
        glm::length(anchorEast - cache.anchorEast) <= 1.0e-7f) {
        return cache.triangleCount;
    }

    // Use the same live Delaunay collar as SurfaceEmitVisibleQuads (#108).
    std::array<engine::gpu::GpuHorizonSeamTriangle, engine::gpu::kMaxHorizonSeamTriangles> seamTriangles{};
    const std::uint32_t triangleCount =
        engine::gpu::buildHorizonSeamPatchTriangles(planetGrid, surfaceAnchor, seamTriangles);
    if (triangleCount == 0U) {
        return 0U;
    }
    if (!uploadBufferWithinCommandBuffer(
            resources.gpuDevice,
            commandBuffer,
            resources.probeHorizonSeamPatchBuffer,
            resources.probeHorizonSeamPatchUploadBuffer,
            seamTriangles.data(),
            triangleCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuHorizonSeamTriangle))
        )) {
        return std::nullopt;
    }
    cache = {commandBuffer, triangleCount, planetGrid.totalCellCount, anchorUp, anchorEast};
    return triangleCount;
}

} // namespace

void resolveProbeHorizonSeamSubmission(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer,
    bool submitted
) noexcept {
    auto& cache = resources.probeHorizonSeamPatchCache;
    if (commandBuffer == nullptr || cache.recordingCommandBuffer != commandBuffer) {
        return;
    }
    if (submitted) {
        cache.recordingCommandBuffer = nullptr;
    } else {
        // SDL_GPU cycling can already have changed the active backing at record time.
        cache = {};
    }
}

bool dispatchSurfaceRaymarchProbe(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit
) noexcept {
    const auto seamTriangleCount = recordProbeHorizonSeamPatch(resources, commandBuffer, worldState);
    if (!seamTriangleCount) {
        return false;
    }

    SDL_GPUStorageBufferReadWriteBinding probeBinding{resources.probeOutputBuffer, true};
    SDL_GPUComputePass* probePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &probeBinding, 1U);
    if (probePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(probePass, resources.surfaceProbePipeline);
    SDL_GPUBuffer* inputBuffers[4] = {
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.probeHorizonSeamPatchBuffer,
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
        resources.materialTableBuffer,
    };
    SDL_BindGPUComputeStorageBuffers(probePass, 0U, inputBuffers, 4U);

    float seamCountBits = 0.0f;
    std::memcpy(&seamCountBits, &*seamTriangleCount, sizeof(seamCountBits));

    const auto reliefEnvelope = engine::world::computePlanetarySurfaceReliefEnvelope(worldState);
    const float derivedProbeMaxDistanceMeters = engine::gpu::computeDerivedGpuSurfaceProbeMaxDistanceMeters(
        static_cast<double>(cameraRayOriginMeters.y),
        static_cast<double>(cameraRayOriginMeters.x),
        static_cast<double>(-cameraRayOriginMeters.z),
        reliefEnvelope.minSurfaceElevationMeters,
        worldState.planetConfiguration.planetRadiusMeters
    );

    SurfaceProbeUniforms probeUniforms{};
    probeUniforms.rayOriginMeters = glm::vec4{
        cameraRayOriginMeters,
        static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
    };
    probeUniforms.rayDirectionUnit =
        glm::vec4{cameraRayDirectionUnit, derivedProbeMaxDistanceMeters};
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
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
        seamCountBits,
    };
    probeUniforms.domainRemainderEastMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderEastMeters[0]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[1]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[2]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[3]),
    };
    probeUniforms.domainRemainderNorthMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderNorthMeters[0]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[1]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[2]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[3]),
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &probeUniforms, sizeof(probeUniforms));
    SDL_DispatchGPUCompute(probePass, 1U, 4U, 1U);
    SDL_EndGPUComputePass(probePass);
    return true;
}

} // namespace derivean::render::simulation
