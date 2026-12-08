// Cohesive GPU reconstruction and initialization of all surface domains from one anchor and authoritative planet patch (252 lines).
#include "surface/fn/InitializeSurfaceDomains.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "surface/type/SurfaceInitializeUniforms.hpp"
#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace derivean::render::simulation {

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

} // namespace derivean::render::simulation
