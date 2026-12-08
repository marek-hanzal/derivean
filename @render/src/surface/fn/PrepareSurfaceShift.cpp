// Cohesive scratch preparation for one atomic surface shift, preserving staging, compute and ledger order (319 lines).
#include "surface/fn/DispatchSurfaceShift.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"
#include "surface/ledger/type/SurfaceLedgerAccumulateUniforms.hpp"
#include "surface/type/SurfaceShiftUniforms.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kGroupsPerDomain = 64U * 64U;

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

} // namespace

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

} // namespace derivean::render::simulation
