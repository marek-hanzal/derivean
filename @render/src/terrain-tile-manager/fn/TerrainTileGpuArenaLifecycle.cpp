#include "terrain-tile-manager/fn/TerrainTileGpuArenas.hpp"

#include "archetype-fluid/fn/TileFluidGpuArenaTransfer.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/fn/BuildCdlodStitchedIndices.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"

namespace derivean::render::terrainTileManager {
namespace {

void clearPendingFlagsOnAllArenas(TerrainTileGpuArenaState& arenaState) noexcept {
    arenaState.cdlodArena.hasPendingIncrementalUpload = arenaState.cdlodArena.hasPendingFullRebuild = false;
    arenaState.volumetricArena.hasPendingIncrementalUpload = arenaState.volumetricArena.hasPendingFullRebuild = false;
    arenaState.opaqueFluidArena.hasPendingIncrementalUpload = arenaState.opaqueFluidArena.hasPendingFullRebuild = false;
    arenaState.translucentFluidArena.hasPendingIncrementalUpload =
        arenaState.translucentFluidArena.hasPendingFullRebuild = false;
}

} // namespace

void releaseTerrainTileGpuArenas(SDL_GPUDevice* device, TerrainTileGpuArenaState& arenaState) noexcept {
    detail::releaseStaticCdlodStitchedIndexBuffer(device, arenaState.staticCdlodIndexState);
    archetypeFluid::detail::releaseStaticFluidStitchedIndexBuffer(device, arenaState.staticFluidIndexState);
    if (device != nullptr) {
        const auto releaseBuffer = [&](SDL_GPUBuffer* buffer) noexcept {
            if (buffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, buffer);
            }
        };
        const auto releaseTransfer = [&](SDL_GPUTransferBuffer* transfer) noexcept {
            if (transfer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, transfer);
            }
        };
        releaseTransfer(arenaState.cdlodArena.transferBuffer);
        releaseBuffer(arenaState.cdlodArena.vertexStorageBuffer);
        releaseTransfer(arenaState.volumetricArena.transferBuffer);
        releaseBuffer(arenaState.volumetricArena.indexBuffer);
        releaseBuffer(arenaState.volumetricArena.vertexStorageBuffer);
        releaseTransfer(arenaState.opaqueFluidArena.transferBuffer);
        releaseBuffer(arenaState.opaqueFluidArena.vertexStorageBuffer);
        releaseTransfer(arenaState.translucentFluidArena.transferBuffer);
        releaseBuffer(arenaState.translucentFluidArena.vertexStorageBuffer);
    }
    arenaState = {};
}

void invalidateTerrainTileGpuArenas(TerrainTileGpuArenaState& arenaState) noexcept {
    arenaState.residentTiles.clear();
    arenaState.residentTilePayloads.clear();
    arenaState.pendingSlotMutations.clear();
    arenaState.cdlodArena.vertexHighWaterCount = 0U;
    arenaState.volumetricArena.vertexHighWaterCount = arenaState.volumetricArena.indexHighWaterCount = 0U;
    arenaState.opaqueFluidArena.vertexHighWaterCount = arenaState.translucentFluidArena.vertexHighWaterCount = 0U;
    clearPendingFlagsOnAllArenas(arenaState);
    arenaState.cdlodArena.requiresFullRebuild = arenaState.volumetricArena.requiresFullRebuild =
        arenaState.opaqueFluidArena.requiresFullRebuild = arenaState.translucentFluidArena.requiresFullRebuild = true;
    arenaState.lastUploadedBytes = 0U;
}

std::size_t computeAllocatedTerrainTileGpuBytes(const TerrainTileGpuArenaState& arenaState) noexcept {
    return static_cast<std::size_t>(arenaState.cdlodArena.vertexCapacityCount) * sizeof(CdlodTerrainGpuVertex) +
           static_cast<std::size_t>(arenaState.volumetricArena.vertexCapacityCount) *
               sizeof(world::VolumetricTerrainGpuVertex) +
           static_cast<std::size_t>(arenaState.volumetricArena.indexCapacityCount) * sizeof(std::uint16_t) +
           static_cast<std::size_t>(arenaState.opaqueFluidArena.vertexCapacityCount) *
               sizeof(archetypeFluid::ArchetypeFluidGpuVertex) +
           static_cast<std::size_t>(arenaState.translucentFluidArena.vertexCapacityCount) *
               sizeof(archetypeFluid::ArchetypeFluidGpuVertex);
}

void finishTerrainTileGpuArenaSubmission(TerrainTileGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    arenaState.staticCdlodIndexState.initialized =
        arenaState.staticCdlodIndexState.initialized ||
        (wasSubmitted && arenaState.staticCdlodIndexState.pendingInitialization);
    arenaState.staticCdlodIndexState.pendingInitialization = false;
    arenaState.staticFluidIndexState.initialized =
        arenaState.staticFluidIndexState.initialized ||
        (wasSubmitted && arenaState.staticFluidIndexState.pendingInitialization);
    arenaState.staticFluidIndexState.pendingInitialization = false;
    if (!wasSubmitted) {
        if (arenaState.cdlodArena.hasPendingFullRebuild || arenaState.volumetricArena.hasPendingFullRebuild ||
            arenaState.opaqueFluidArena.hasPendingFullRebuild ||
            arenaState.translucentFluidArena.hasPendingFullRebuild) {
            invalidateTerrainTileGpuArenas(arenaState);
            return;
        }
        for (auto iterator = arenaState.pendingSlotMutations.rbegin();
             iterator != arenaState.pendingSlotMutations.rend(); ++iterator) {
            if (iterator->previousSlot.has_value()) {
                arenaState.residentTiles.insert_or_assign(iterator->boundsKey, *iterator->previousSlot);
            } else {
                arenaState.residentTiles.erase(iterator->boundsKey);
                arenaState.residentTilePayloads.erase(iterator->boundsKey);
            }
        }
        if (arenaState.cdlodArena.hasPendingIncrementalUpload) {
            arenaState.cdlodArena.vertexHighWaterCount = arenaState.cdlodArena.previousVertexHighWaterCount;
        }
        if (arenaState.volumetricArena.hasPendingIncrementalUpload) {
            arenaState.volumetricArena.vertexHighWaterCount = arenaState.volumetricArena.previousVertexHighWaterCount;
            arenaState.volumetricArena.indexHighWaterCount = arenaState.volumetricArena.previousIndexHighWaterCount;
        }
        if (arenaState.opaqueFluidArena.hasPendingIncrementalUpload) {
            arenaState.opaqueFluidArena.vertexHighWaterCount = arenaState.opaqueFluidArena.previousVertexHighWaterCount;
        }
        if (arenaState.translucentFluidArena.hasPendingIncrementalUpload) {
            arenaState.translucentFluidArena.vertexHighWaterCount =
                arenaState.translucentFluidArena.previousVertexHighWaterCount;
        }
    }
    arenaState.pendingSlotMutations.clear();
    clearPendingFlagsOnAllArenas(arenaState);
}

} // namespace derivean::render::terrainTileManager
