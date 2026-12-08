#include "surface/fn/DispatchSurfaceShift.hpp"
#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"
#include <cstdint>

namespace derivean::render::simulation {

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

} // namespace derivean::render::simulation
