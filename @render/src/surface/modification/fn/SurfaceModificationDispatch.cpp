// Cohesive GPU compute pass encoders for sphere-anchored local surface modification and domain-scoped persistent-site compositing (#113, 307 lines).
#include "surface/modification/fn/SurfaceModificationDispatch.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "surface/fn/PrepareSurfaceBufferWrites.hpp"
#include "surface/modification/type/SurfaceCompositeSiteUniforms.hpp"
#include "surface/ledger/type/SurfaceLedgerAccumulateUniforms.hpp"
#include "surface/modification/type/SurfaceModificationUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kGroupsPerDomain = 64U * 64U;

bool dispatchAllDomainLedgerAccumulation(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t domainMask
) noexcept {
    if (commandBuffer == nullptr || activeDomainBoundaryLedgerBuffer(resources) == nullptr ||
        resources.surfaceLedgerAccumulatePipeline == nullptr ||
        resources.groupFluxScratchBuffer == nullptr) {
        return false;
    }
    SDL_GPUStorageBufferReadWriteBinding ledgerBinding{activeDomainBoundaryLedgerBuffer(resources), false};
    SDL_GPUComputePass* accumulatePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &ledgerBinding, 1U);
    if (accumulatePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(accumulatePass, resources.surfaceLedgerAccumulatePipeline);
    SDL_GPUBuffer* scratchInput = resources.groupFluxScratchBuffer;
    SDL_BindGPUComputeStorageBuffers(accumulatePass, 0U, &scratchInput, 1U);
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        if ((domainMask & (1U << domainIndex)) == 0U) {
            continue;
        }
        SurfaceLedgerAccumulateUniforms accumulateUniforms{};
        accumulateUniforms.targetDomainIndex = domainIndex;
        accumulateUniforms.scratchStartOffset = domainIndex * kGroupsPerDomain;
        accumulateUniforms.scratchEntryCount = kGroupsPerDomain;
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &accumulateUniforms, sizeof(accumulateUniforms));
        SDL_DispatchGPUCompute(accumulatePass, 1U, 1U, 1U);
    }
    SDL_EndGPUComputePass(accumulatePass);
    return true;
}

bool uploadSelectedDomainSlicesToBuffer(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const std::vector<engine::gpu::GpuSurfaceCellState>& sourceCells,
    std::uint32_t domainMask
) noexcept {
    if (gpuDevice == nullptr || commandBuffer == nullptr || destinationBuffer == nullptr ||
        uploadStagingBuffer == nullptr || sourceCells.size() != engine::gpu::gpuSurfaceTotalCellCount ||
        domainMask == 0U) {
        return false;
    }
    constexpr std::uint32_t bytesPerDomain =
        engine::gpu::gpuSurfaceCellsPerDomain * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, uploadStagingBuffer, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    auto* mappedBytes = static_cast<std::uint8_t*>(mappedPointer);
    const auto* sourceBytes = reinterpret_cast<const std::uint8_t*>(sourceCells.data());
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        if ((domainMask & (1U << domainIndex)) == 0U) {
            continue;
        }
        const std::uint32_t domainByteOffset = domainIndex * bytesPerDomain;
        std::memcpy(mappedBytes + domainByteOffset, sourceBytes + domainByteOffset, bytesPerDomain);
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, uploadStagingBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        if ((domainMask & (1U << domainIndex)) == 0U) {
            continue;
        }
        const std::uint32_t domainByteOffset = domainIndex * bytesPerDomain;
        SDL_GPUTransferBufferLocation transferSource{uploadStagingBuffer, domainByteOffset};
        SDL_GPUBufferRegion bufferDestination{destinationBuffer, domainByteOffset, bytesPerDomain};
        SDL_UploadToGPUBuffer(copyPass, &transferSource, &bufferDestination, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace

bool dispatchApplySurfaceLocalModification(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    const engine::voxel::SurfaceLocalModification& modification
) noexcept {
    if (commandBuffer == nullptr || resources.gpuDevice == nullptr ||
        resources.surfaceApplyModificationPipeline == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        modification.radiusMeters <= 0.0) {
        return false;
    }
    if (!prepareSurfaceBufferWrites(commandBuffer, resources, {.surfaceCells = true, .boundaryLedger = true})) {
        return false;
    }

    (void)primaryFluidMaterial;
    const float radiativeFloorTemperatureKelvin =
        planetConfiguration.enableRadiativeCoolingToSpace
            ? static_cast<float>(std::min(
                  planetConfiguration.minimumTemperatureKelvin,
                  planetConfiguration.spaceBackgroundTemperatureKelvin
              ))
            : -1.0f;

    using derivean::simulation::math::computeDotProduct;
    using derivean::simulation::math::normalizeVector;
    const auto normalizedCenter = normalizeVector(modification.centerUnitDirection);

    SurfaceModificationUniforms uniforms{};
    uniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    uniforms.domainRemainderEastMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderEastMeters[0]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[1]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[2]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[3]),
    };
    uniforms.domainRemainderNorthMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderNorthMeters[0]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[1]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[2]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[3]),
    };
    uniforms.centerEastNorthUpAndRadiusMeters = glm::vec4{
        static_cast<float>(computeDotProduct(normalizedCenter, activeAnchor.eastAxis)),
        static_cast<float>(computeDotProduct(normalizedCenter, activeAnchor.northAxis)),
        static_cast<float>(computeDotProduct(normalizedCenter, activeAnchor.upAxis)),
        static_cast<float>(modification.radiusMeters),
    };
    uniforms.planetRadiusAndElevationDeltas = glm::vec4{
        static_cast<float>(std::max(planetConfiguration.planetRadiusMeters, 1.0)),
        modification.bedrockElevationDeltaMeters,
        modification.fluidDepthDeltaMeters,
        modification.smoothCosineFalloff ? 1.0f : 0.0f,
    };
    uniforms.thermalAndMaterialOverrides = glm::vec4{
        modification.overrideTemperatureKelvin,
        modification.overrideGpuMaterialIndex,
        radiativeFloorTemperatureKelvin,
        0.0f,
    };

    SDL_GPUStorageBufferReadWriteBinding outputBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.groupFluxScratchBuffer, false},
    };
    SDL_GPUComputePass* modifyPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputBindings, 2U);
    if (modifyPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(modifyPass, resources.surfaceApplyModificationPipeline);
    SDL_GPUBuffer* materialInput = resources.materialTableBuffer;
    SDL_BindGPUComputeStorageBuffers(modifyPass, 0U, &materialInput, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, static_cast<std::uint32_t>(sizeof(uniforms)));
    SDL_DispatchGPUCompute(modifyPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
    SDL_EndGPUComputePass(modifyPass);

    return dispatchAllDomainLedgerAccumulation(commandBuffer, resources, 0xFU);
}

bool dispatchCompositeSinglePersistentSite(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const PersistentModifiedSurfaceSite& site,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    double compositeRadiusMeters,
    std::uint32_t domainMask
) noexcept {
    if (commandBuffer == nullptr || resources.gpuDevice == nullptr ||
        resources.surfaceCompositePersistentSitePipeline == nullptr ||
        !site.hasEvolvedSnapshot ||
        site.evolvedSurfaceCellStates.size() != engine::gpu::gpuSurfaceTotalCellCount ||
        domainMask == 0U) {
        return false;
    }

    if (!prepareSurfaceBufferWrites(commandBuffer, resources, {.surfaceCells = true, .boundaryLedger = true})) {
        return false;
    }
    const std::uint32_t inactiveSurfaceIndex = selectWritableSurfaceBufferIndex(resources);
    if (resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.surfaceCellStateBuffers[inactiveSurfaceIndex] == nullptr) {
        return false;
    }
    if (!uploadSelectedDomainSlicesToBuffer(
            resources.gpuDevice,
            commandBuffer,
            resources.surfaceCellStateBuffers[inactiveSurfaceIndex],
            resources.surfaceUploadStagingBuffer,
            site.evolvedSurfaceCellStates,
            domainMask
        )) {
        return false;
    }

    using derivean::simulation::math::computeDotProduct;
    const auto& siteDirection = site.canonicalAnchor.anchorDirection;
    const auto& siteEastAxis = site.canonicalAnchor.eastAxis;
    const auto& siteNorthAxis = site.canonicalAnchor.northAxis;
    const auto& siteUpAxis = site.canonicalAnchor.upAxis;
    const auto& activeEastAxis = activeAnchor.eastAxis;
    const auto& activeNorthAxis = activeAnchor.northAxis;
    const auto& activeUpAxis = activeAnchor.upAxis;

    SurfaceCompositeSiteUniforms uniforms{};
    uniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    uniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };
    uniforms.activeRemainderEastMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderEastMeters[0]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[1]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[2]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[3]),
    };
    uniforms.activeRemainderNorthMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderNorthMeters[0]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[1]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[2]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[3]),
    };
    uniforms.siteCenterActiveEastNorthUpAndRadiusMeters = glm::vec4{
        static_cast<float>(computeDotProduct(siteDirection, activeEastAxis)),
        static_cast<float>(computeDotProduct(siteDirection, activeNorthAxis)),
        static_cast<float>(computeDotProduct(siteDirection, activeUpAxis)),
        static_cast<float>(compositeRadiusMeters),
    };
    uniforms.activeToSiteRowEastAndPlanetRadius = glm::vec4{
        static_cast<float>(computeDotProduct(siteEastAxis, activeEastAxis)),
        static_cast<float>(computeDotProduct(siteEastAxis, activeNorthAxis)),
        static_cast<float>(computeDotProduct(siteEastAxis, activeUpAxis)),
        static_cast<float>(std::max(activeAnchor.planetRadiusMeters, 1.0)),
    };
    uniforms.activeToSiteRowNorthAndDomainMask = glm::vec4{
        static_cast<float>(computeDotProduct(siteNorthAxis, activeEastAxis)),
        static_cast<float>(computeDotProduct(siteNorthAxis, activeNorthAxis)),
        static_cast<float>(computeDotProduct(siteNorthAxis, activeUpAxis)),
        static_cast<float>(domainMask),
    };
    uniforms.activeToSiteRowUpAndUnused = glm::vec4{
        static_cast<float>(computeDotProduct(siteUpAxis, activeEastAxis)),
        static_cast<float>(computeDotProduct(siteUpAxis, activeNorthAxis)),
        static_cast<float>(computeDotProduct(siteUpAxis, activeUpAxis)),
        0.0f,
    };

    SDL_GPUStorageBufferReadWriteBinding outputBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.groupFluxScratchBuffer, false},
    };
    SDL_GPUComputePass* compositePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputBindings, 2U);
    if (compositePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(compositePass, resources.surfaceCompositePersistentSitePipeline);
    SDL_GPUBuffer* readOnlyInputs[2] = {
        resources.surfaceCellStateBuffers[inactiveSurfaceIndex],
        resources.materialTableBuffer,
    };
    SDL_BindGPUComputeStorageBuffers(compositePass, 0U, readOnlyInputs, 2U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, static_cast<std::uint32_t>(sizeof(uniforms)));
    SDL_DispatchGPUCompute(compositePass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
    SDL_EndGPUComputePass(compositePass);

    return dispatchAllDomainLedgerAccumulation(commandBuffer, resources, domainMask);
}

} // namespace derivean::render::simulation
