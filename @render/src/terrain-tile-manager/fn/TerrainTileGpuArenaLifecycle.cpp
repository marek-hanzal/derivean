#include "terrain-tile-manager/fn/TerrainTileGpuArenas.hpp"

#include "archetype-fluid/fn/TileFluidGpuArenaTransfer.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/fn/BuildCdlodStitchedIndices.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"

namespace derivean::render::terrainTileManager {
namespace {

void releaseBufferIfNonNull(SDL_GPUDevice* device, SDL_GPUBuffer*& bufferInOut) noexcept {
    if (device != nullptr && bufferInOut != nullptr) {
        SDL_ReleaseGPUBuffer(device, bufferInOut);
    }
    bufferInOut = nullptr;
}

template <typename FixedArenaType>
void commitOrRollbackFixedSlotArena(SDL_GPUDevice* device, FixedArenaType& arena, bool wasSubmitted) noexcept {
    if (!arena.hasPendingMutation) {
        return;
    }
    if (wasSubmitted) {
        releaseBufferIfNonNull(device, arena.retiredVertexStorageBuffer);
    } else {
        if (arena.retiredVertexStorageBuffer != nullptr) {
            releaseBufferIfNonNull(device, arena.vertexStorageBuffer);
            arena.vertexStorageBuffer = arena.retiredVertexStorageBuffer;
            arena.retiredVertexStorageBuffer = nullptr;
        }
        arena.vertexCapacityCount = arena.previousVertexCapacityCount;
        arena.slotCapacityCount = arena.previousSlotCapacityCount;
        arena.allocatedSlotCount = arena.previousAllocatedSlotCount;
        arena.freeSlotIndices = arena.previousFreeSlotIndices;
    }
    arena.previousFreeSlotIndices.clear();
    arena.hasPendingMutation = false;
}

void commitOrRollbackVolumetricArena(SDL_GPUDevice* device, TerrainTileGpuArenaState::VolumetricSolidArena& arena,
                                     bool wasSubmitted) noexcept {
    if (!arena.hasPendingMutation) {
        return;
    }
    if (wasSubmitted) {
        releaseBufferIfNonNull(device, arena.retiredVertexStorageBuffer);
        releaseBufferIfNonNull(device, arena.retiredIndexBuffer);
    } else {
        if (arena.retiredVertexStorageBuffer != nullptr) {
            releaseBufferIfNonNull(device, arena.vertexStorageBuffer);
            arena.vertexStorageBuffer = arena.retiredVertexStorageBuffer;
            arena.retiredVertexStorageBuffer = nullptr;
        }
        if (arena.retiredIndexBuffer != nullptr) {
            releaseBufferIfNonNull(device, arena.indexBuffer);
            arena.indexBuffer = arena.retiredIndexBuffer;
            arena.retiredIndexBuffer = nullptr;
        }
        arena.vertexCapacityCount = arena.previousVertexCapacityCount;
        arena.indexCapacityCount = arena.previousIndexCapacityCount;
        arena.vertexHighWaterCount = arena.previousVertexHighWaterCount;
        arena.indexHighWaterCount = arena.previousIndexHighWaterCount;
        arena.freeVertexRanges = arena.previousFreeVertexRanges;
        arena.freeIndexRanges = arena.previousFreeIndexRanges;
    }
    arena.previousFreeVertexRanges.clear();
    arena.previousFreeIndexRanges.clear();
    arena.hasPendingMutation = false;
}

} // namespace

void releaseTerrainTileGpuArenas(SDL_GPUDevice* device, TerrainTileGpuArenaState& arenaState) noexcept {
    SDL_GPUDevice* resolvedDevice = device != nullptr ? device : arenaState.ownerDevice;
    detail::releaseStaticCdlodStitchedIndexBuffer(resolvedDevice, arenaState.staticCdlodIndexState);
    archetypeFluid::detail::releaseStaticFluidStitchedIndexBuffer(resolvedDevice, arenaState.staticFluidIndexState);
    if (resolvedDevice != nullptr && arenaState.sharedUploadTransferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(resolvedDevice, arenaState.sharedUploadTransferBuffer);
        arenaState.sharedUploadTransferBuffer = nullptr;
    }
    for (SDL_GPUBuffer*& deferredBuffer : arenaState.deferredReleaseBuffers) {
        releaseBufferIfNonNull(resolvedDevice, deferredBuffer);
    }
    arenaState.deferredReleaseBuffers.clear();
    releaseBufferIfNonNull(resolvedDevice, arenaState.cdlodArena.vertexStorageBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.cdlodArena.retiredVertexStorageBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.volumetricArena.vertexStorageBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.volumetricArena.retiredVertexStorageBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.volumetricArena.indexBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.volumetricArena.retiredIndexBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.opaqueFluidArena.vertexStorageBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.opaqueFluidArena.retiredVertexStorageBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.translucentFluidArena.vertexStorageBuffer);
    releaseBufferIfNonNull(resolvedDevice, arenaState.translucentFluidArena.retiredVertexStorageBuffer);
    arenaState = {};
}

void invalidateTerrainTileGpuArenas(TerrainTileGpuArenaState& arenaState) noexcept {
    SDL_GPUDevice* device = arenaState.ownerDevice;
    for (SDL_GPUBuffer*& deferredBuffer : arenaState.deferredReleaseBuffers) {
        releaseBufferIfNonNull(device, deferredBuffer);
    }
    arenaState.deferredReleaseBuffers.clear();
    releaseBufferIfNonNull(device, arenaState.cdlodArena.retiredVertexStorageBuffer);
    releaseBufferIfNonNull(device, arenaState.volumetricArena.retiredVertexStorageBuffer);
    releaseBufferIfNonNull(device, arenaState.volumetricArena.retiredIndexBuffer);
    releaseBufferIfNonNull(device, arenaState.opaqueFluidArena.retiredVertexStorageBuffer);
    releaseBufferIfNonNull(device, arenaState.translucentFluidArena.retiredVertexStorageBuffer);

    arenaState.residentTiles.clear();
    arenaState.residentArchetypeInstances.clear();
    arenaState.pendingSlotMutations.clear();
    arenaState.newlyCommittedBounds.clear();

    arenaState.cdlodArena.allocatedSlotCount = 0U;
    arenaState.cdlodArena.freeSlotIndices.clear();
    arenaState.cdlodArena.previousFreeSlotIndices.clear();
    arenaState.cdlodArena.hasPendingMutation = false;

    arenaState.volumetricArena.vertexHighWaterCount = arenaState.volumetricArena.indexHighWaterCount = 0U;
    arenaState.volumetricArena.freeVertexRanges.clear();
    arenaState.volumetricArena.freeIndexRanges.clear();
    arenaState.volumetricArena.previousFreeVertexRanges.clear();
    arenaState.volumetricArena.previousFreeIndexRanges.clear();
    arenaState.volumetricArena.hasPendingMutation = false;

    arenaState.opaqueFluidArena.allocatedSlotCount = 0U;
    arenaState.opaqueFluidArena.freeSlotIndices.clear();
    arenaState.opaqueFluidArena.previousFreeSlotIndices.clear();
    arenaState.opaqueFluidArena.hasPendingMutation = false;

    arenaState.translucentFluidArena.allocatedSlotCount = 0U;
    arenaState.translucentFluidArena.freeSlotIndices.clear();
    arenaState.translucentFluidArena.previousFreeSlotIndices.clear();
    arenaState.translucentFluidArena.hasPendingMutation = false;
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
               sizeof(archetypeFluid::ArchetypeFluidGpuVertex) +
           static_cast<std::size_t>(arenaState.sharedUploadTransferCapacityBytes);
}

void finishTerrainTileGpuArenaSubmission(TerrainTileGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    SDL_GPUDevice* device = arenaState.ownerDevice;
    arenaState.staticCdlodIndexState.initialized =
        arenaState.staticCdlodIndexState.initialized ||
        (wasSubmitted && arenaState.staticCdlodIndexState.pendingInitialization);
    arenaState.staticCdlodIndexState.pendingInitialization = false;
    arenaState.staticFluidIndexState.initialized =
        arenaState.staticFluidIndexState.initialized ||
        (wasSubmitted && arenaState.staticFluidIndexState.pendingInitialization);
    arenaState.staticFluidIndexState.pendingInitialization = false;

    for (SDL_GPUBuffer*& deferredBuffer : arenaState.deferredReleaseBuffers) {
        releaseBufferIfNonNull(device, deferredBuffer);
    }
    arenaState.deferredReleaseBuffers.clear();
    commitOrRollbackFixedSlotArena(device, arenaState.cdlodArena, wasSubmitted);
    commitOrRollbackVolumetricArena(device, arenaState.volumetricArena, wasSubmitted);
    commitOrRollbackFixedSlotArena(device, arenaState.opaqueFluidArena, wasSubmitted);
    commitOrRollbackFixedSlotArena(device, arenaState.translucentFluidArena, wasSubmitted);

    if (!wasSubmitted) {
        for (auto iterator = arenaState.pendingSlotMutations.rbegin();
             iterator != arenaState.pendingSlotMutations.rend(); ++iterator) {
            if (iterator->previousSlot.has_value()) {
                arenaState.residentTiles.insert_or_assign(iterator->boundsKey, *iterator->previousSlot);
            } else {
                arenaState.residentTiles.erase(iterator->boundsKey);
            }
            if (iterator->previousInstances) {
                arenaState.residentArchetypeInstances.insert_or_assign(iterator->boundsKey,
                                                                       iterator->previousInstances);
            } else {
                arenaState.residentArchetypeInstances.erase(iterator->boundsKey);
            }
        }
        arenaState.newlyCommittedBounds.clear();
    }
    arenaState.pendingSlotMutations.clear();
}

} // namespace derivean::render::terrainTileManager
