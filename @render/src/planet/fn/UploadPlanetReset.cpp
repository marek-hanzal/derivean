#include "planet/fn/UploadPlanetReset.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace derivean::render::simulation {

bool uploadPlanetResetStateWithinCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetPlanetBufferIndex,
    std::uint32_t targetAnchorInteriorBufferIndex,
    std::span<const engine::gpu::GpuPlanetCellState> planetCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    bool includeSurfaceResetPayloads,
    std::uint32_t targetBoundaryLedgerBufferIndex,
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>* boundaryLedger,
    const engine::gpu::SurfacePlanetSpatialPatch* surfacePlanetSpatialPatch
) noexcept {
    if (commandBuffer == nullptr ||
        resources.gpuDevice == nullptr ||
        targetPlanetBufferIndex >= resources.planetCellStateBuffers.size() ||
        targetPlanetBufferIndex >= resources.planetMantleLayerBuffers.size() ||
        targetAnchorInteriorBufferIndex >= resources.surfaceAnchorInteriorBuffers.size() ||
        resources.planetCellStateBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[targetPlanetBufferIndex] == nullptr ||
        resources.surfaceAnchorInteriorBuffers[targetAnchorInteriorBufferIndex] == nullptr ||
        resources.planetUploadStagingBuffer == nullptr ||
        resources.planetMantleLayerUploadStagingBuffer == nullptr ||
        resources.surfaceAnchorInteriorUploadBuffer == nullptr ||
        resources.planetCellCount == 0U ||
        planetCellStates.size() != resources.planetCellCount ||
        planetMantleLayerStates.size() != resources.planetCellCount) {
        return false;
    }

    const bool hasSpatialPatch =
        includeSurfaceResetPayloads &&
        (surfacePlanetSpatialPatch != nullptr) &&
        surfacePlanetSpatialPatch->hasSpatialSamples &&
        (surfacePlanetSpatialPatch->triangleCount > 0U);
    const std::uint32_t patchTriangleCount = hasSpatialPatch
        ? std::min(surfacePlanetSpatialPatch->triangleCount, engine::gpu::kMaxSurfacePlanetPatchTriangles)
        : 0U;
    const std::uint32_t spatialPatchByteCount =
        patchTriangleCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfacePlanetDelaunayTriangle));

    if (includeSurfaceResetPayloads) {
        if (boundaryLedger == nullptr ||
            targetBoundaryLedgerBufferIndex >= resources.domainBoundaryLedgerBuffers.size() ||
            resources.domainBoundaryLedgerBuffers[targetBoundaryLedgerBufferIndex] == nullptr ||
            resources.ledgerUploadStagingBuffer == nullptr) {
            return false;
        }
        if (hasSpatialPatch &&
            (resources.surfacePlanetPatchBuffer == nullptr ||
             resources.surfacePlanetPatchUploadBuffer == nullptr ||
             spatialPatchByteCount == 0U)) {
            return false;
        }
    }

    const std::uint32_t planetCellByteCount =
        static_cast<std::uint32_t>(planetCellStates.size() * sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        static_cast<std::uint32_t>(planetMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState));
    const std::uint32_t anchorInteriorByteCount =
        static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));
    const std::uint32_t boundaryLedgerByteCount =
        engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));

    // Stage every required payload before opening any copy pass so a staging-map failure on planet,
    // mantle, anchor interior, surface boundary ledger, or spatial patch records zero GPU copy
    // commands and leaves every live GPU buffer and reset flag untouched (#134).
    void* mappedPlanetCells = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.planetUploadStagingBuffer, true
    );
    if (mappedPlanetCells == nullptr) {
        return false;
    }
    std::memcpy(mappedPlanetCells, planetCellStates.data(), planetCellByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetUploadStagingBuffer);

    void* mappedMantleLayers = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.planetMantleLayerUploadStagingBuffer, true
    );
    if (mappedMantleLayers == nullptr) {
        return false;
    }
    std::memcpy(mappedMantleLayers, planetMantleLayerStates.data(), mantleLayerByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetMantleLayerUploadStagingBuffer);

    void* mappedAnchorInterior = SDL_MapGPUTransferBuffer(
        resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer, true
    );
    if (mappedAnchorInterior == nullptr) {
        return false;
    }
    std::memcpy(mappedAnchorInterior, &anchorInteriorColumn, anchorInteriorByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorUploadBuffer);

    if (includeSurfaceResetPayloads) {
        void* mappedBoundaryLedger = SDL_MapGPUTransferBuffer(
            resources.gpuDevice, resources.ledgerUploadStagingBuffer, true
        );
        if (mappedBoundaryLedger == nullptr) {
            return false;
        }
        std::memcpy(mappedBoundaryLedger, boundaryLedger->data(), boundaryLedgerByteCount);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.ledgerUploadStagingBuffer);

        if (hasSpatialPatch) {
            void* mappedSpatialPatch = SDL_MapGPUTransferBuffer(
                resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer, true
            );
            if (mappedSpatialPatch == nullptr) {
                return false;
            }
            std::memcpy(mappedSpatialPatch, surfacePlanetSpatialPatch->triangles.data(), spatialPatchByteCount);
            SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfacePlanetPatchUploadBuffer);
        }
    }

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }

    // Disable destination buffer cycling on every reset upload so cancelling or failing to submit
    // `commandBuffer` (including executed-command-buffer null-fence rollbacks) never swaps out or
    // overwrites the committed active GPU buffer handles (#134).
    SDL_GPUTransferBufferLocation planetCellSource{resources.planetUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion planetCellDestination{
        resources.planetCellStateBuffers[targetPlanetBufferIndex], 0U, planetCellByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &planetCellSource, &planetCellDestination, false);

    SDL_GPUTransferBufferLocation mantleLayerSource{resources.planetMantleLayerUploadStagingBuffer, 0U};
    SDL_GPUBufferRegion mantleLayerDestination{
        resources.planetMantleLayerBuffers[targetPlanetBufferIndex], 0U, mantleLayerByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &mantleLayerSource, &mantleLayerDestination, false);

    SDL_GPUTransferBufferLocation anchorInteriorSource{resources.surfaceAnchorInteriorUploadBuffer, 0U};
    SDL_GPUBufferRegion anchorInteriorDestination{
        resources.surfaceAnchorInteriorBuffers[targetAnchorInteriorBufferIndex], 0U, anchorInteriorByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &anchorInteriorSource, &anchorInteriorDestination, false);

    if (includeSurfaceResetPayloads) {
        SDL_GPUTransferBufferLocation boundaryLedgerSource{resources.ledgerUploadStagingBuffer, 0U};
        SDL_GPUBufferRegion boundaryLedgerDestination{
            resources.domainBoundaryLedgerBuffers[targetBoundaryLedgerBufferIndex], 0U, boundaryLedgerByteCount
        };
        SDL_UploadToGPUBuffer(copyPass, &boundaryLedgerSource, &boundaryLedgerDestination, false);

        if (hasSpatialPatch) {
            SDL_GPUTransferBufferLocation spatialPatchSource{resources.surfacePlanetPatchUploadBuffer, 0U};
            SDL_GPUBufferRegion spatialPatchDestination{
                resources.surfacePlanetPatchBuffer, 0U, spatialPatchByteCount
            };
            SDL_UploadToGPUBuffer(copyPass, &spatialPatchSource, &spatialPatchDestination, false);
        }
    }

    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::simulation
