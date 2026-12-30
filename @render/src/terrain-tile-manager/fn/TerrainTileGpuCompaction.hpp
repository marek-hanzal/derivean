#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuBufferTransfer.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

using CompiledTilePointer = std::shared_ptr<const CompiledTerrainTile>;

[[nodiscard]] inline std::size_t estimateTileUploadBytes(const CompiledTerrainTile& tile) noexcept {
    std::size_t byteCount = 0U;
    if (tile.hasSolidGeometry) {
        if (tile.representationKind == TerrainTileRepresentationKind::CdlodHeightfield) {
            byteCount += tile.cdlodSolidVertices.size() * sizeof(CdlodTerrainGpuVertex);
        } else {
            byteCount += tile.volumetricSolidVertices.size() * sizeof(world::VolumetricTerrainGpuVertex);
            byteCount += tile.volumetricSolidPaddedIndices.size() * sizeof(std::uint16_t);
        }
    }
    if (tile.hasFluidGeometry) {
        byteCount += tile.fluidTile.vertices.size() * sizeof(archetypeFluid::ArchetypeFluidGpuVertex);
    }
    return byteCount;
}

template <typename FixedArenaType> inline void snapshotFixedSlotArenaBeforeMutation(FixedArenaType& arena) {
    if (arena.hasPendingMutation) {
        return;
    }
    arena.previousVertexCapacityCount = arena.vertexCapacityCount;
    arena.previousSlotCapacityCount = arena.slotCapacityCount;
    arena.previousAllocatedSlotCount = arena.allocatedSlotCount;
    arena.previousFreeSlotIndices = arena.freeSlotIndices;
    arena.hasPendingMutation = true;
}

inline void snapshotVolumetricArenaBeforeMutation(TerrainTileGpuArenaState::VolumetricSolidArena& arena) {
    if (arena.hasPendingMutation) {
        return;
    }
    arena.previousVertexCapacityCount = arena.vertexCapacityCount;
    arena.previousIndexCapacityCount = arena.indexCapacityCount;
    arena.previousVertexHighWaterCount = arena.vertexHighWaterCount;
    arena.previousIndexHighWaterCount = arena.indexHighWaterCount;
    arena.previousFreeVertexRanges = arena.freeVertexRanges;
    arena.previousFreeIndexRanges = arena.freeIndexRanges;
    arena.hasPendingMutation = true;
}

inline void returnFreeElementRange(std::vector<FreeGpuElementRange>& freeRangesInOut, std::uint32_t firstElement,
                                   std::uint32_t elementCount) {
    if (elementCount == 0U) {
        return;
    }
    const auto insertPosition =
        std::lower_bound(freeRangesInOut.begin(), freeRangesInOut.end(), firstElement,
                         [](const FreeGpuElementRange& existing, std::uint32_t offset) noexcept {
                             return existing.firstElement < offset;
                         });
    auto inserted = freeRangesInOut.insert(insertPosition, FreeGpuElementRange{firstElement, elementCount});
    if (inserted != freeRangesInOut.begin()) {
        const auto previous = std::prev(inserted);
        if (previous->firstElement + previous->elementCount == inserted->firstElement) {
            previous->elementCount += inserted->elementCount;
            inserted = freeRangesInOut.erase(inserted);
            --inserted;
        }
    }
    const auto next = std::next(inserted);
    if (next != freeRangesInOut.end() && inserted->firstElement + inserted->elementCount == next->firstElement) {
        inserted->elementCount += next->elementCount;
        freeRangesInOut.erase(next);
    }
}

[[nodiscard]] inline bool tryAcquireFreeElementRange(std::vector<FreeGpuElementRange>& freeRangesInOut,
                                                     std::uint32_t requiredCount,
                                                     std::uint32_t& firstElementOut) noexcept {
    for (auto iterator = freeRangesInOut.begin(); iterator != freeRangesInOut.end(); ++iterator) {
        if (iterator->elementCount >= requiredCount) {
            firstElementOut = iterator->firstElement;
            if (iterator->elementCount == requiredCount) {
                freeRangesInOut.erase(iterator);
            } else {
                iterator->firstElement += requiredCount;
                iterator->elementCount -= requiredCount;
            }
            return true;
        }
    }
    return false;
}

inline void recycleResidentSlotSubAllocations(TerrainTileGpuArenaState& arenaState, const TerrainTileGpuSlot& slot) {
    if (slot.cdlodSolidSlot.resident && slot.cdlodSolidSlot.vertexCount == cdlodTileVertexCount) {
        snapshotFixedSlotArenaBeforeMutation(arenaState.cdlodArena);
        arenaState.cdlodArena.freeSlotIndices.push_back(slot.cdlodSolidSlot.firstVertex / cdlodTileVertexCount);
    }
    if (slot.volumetricSolidSlot.resident) {
        snapshotVolumetricArenaBeforeMutation(arenaState.volumetricArena);
        returnFreeElementRange(arenaState.volumetricArena.freeVertexRanges, slot.volumetricSolidSlot.firstVertex,
                               slot.volumetricSolidSlot.vertexCount);
        returnFreeElementRange(arenaState.volumetricArena.freeIndexRanges, slot.volumetricSolidSlot.firstIndex,
                               slot.volumetricSolidSlot.paddedIndexCount);
    }
    if (slot.fluidSlot.resident && slot.fluidSlot.vertexCount == archetypeFluid::archetypeFluidVertexCountPerTile) {
        auto& fluidArena = (slot.fluidSlot.passKind == archetypeFluid::ArchetypeFluidPassKind::Opaque)
                               ? arenaState.opaqueFluidArena
                               : arenaState.translucentFluidArena;
        snapshotFixedSlotArenaBeforeMutation(fluidArena);
        fluidArena.freeSlotIndices.push_back(slot.fluidSlot.firstVertex /
                                             archetypeFluid::archetypeFluidVertexCountPerTile);
    }
}

template <typename SlotMatchPredicate>
[[nodiscard]] inline bool evictOneLeastRecentlyUsedArenaTile(TerrainTileGpuArenaState& arenaState,
                                                             const TerrainTileBoundsSet& incomingBounds,
                                                             const TerrainTileBoundsSet& hotBounds,
                                                             SlotMatchPredicate&& matchesArena) {
    auto bestIterator = arenaState.residentTiles.end();
    bool bestIsCold = false;
    std::uint64_t bestLastUsedFrame = std::numeric_limits<std::uint64_t>::max();

    for (auto iterator = arenaState.residentTiles.begin(); iterator != arenaState.residentTiles.end(); ++iterator) {
        if (incomingBounds.contains(iterator->first) || !matchesArena(iterator->second)) {
            continue;
        }
        const bool isCold = !hotBounds.contains(iterator->first);
        if (!isCold && bestIsCold) {
            continue;
        }
        if ((isCold && !bestIsCold) || iterator->second.lastUsedFrame < bestLastUsedFrame ||
            (iterator->second.lastUsedFrame == bestLastUsedFrame && bestIterator != arenaState.residentTiles.end() &&
             iterator->first < bestIterator->first)) {
            bestIterator = iterator;
            bestIsCold = isCold;
            bestLastUsedFrame = iterator->second.lastUsedFrame;
        }
    }
    if (bestIterator == arenaState.residentTiles.end()) {
        return false;
    }

    std::shared_ptr<const archetypeInstances::CompiledTileArchetypeInstances> previousInstances;
    if (const auto instanceIterator = arenaState.residentArchetypeInstances.find(bestIterator->first);
        instanceIterator != arenaState.residentArchetypeInstances.end()) {
        previousInstances = instanceIterator->second;
        arenaState.residentArchetypeInstances.erase(instanceIterator);
    }
    const TerrainTileGpuSlot evictedSlot = bestIterator->second;
    arenaState.pendingSlotMutations.push_back(PendingTerrainTileSlotMutation{
        .boundsKey = bestIterator->first,
        .previousSlot = evictedSlot,
        .previousInstances = std::move(previousInstances),
    });
    arenaState.residentTiles.erase(bestIterator);
    recycleResidentSlotSubAllocations(arenaState, evictedSlot);
    return true;
}

template <typename FixedArenaType>
[[nodiscard]] inline bool growFixedSlotGpuArenaBuffer(SDL_GPUDevice* device, CoalescedGpuUploadStreamer& streamer,
                                                      TerrainTileGpuArenaState& arenaState, FixedArenaType& arena,
                                                      std::uint32_t verticesPerSlot, std::uint32_t elementStrideBytes,
                                                      std::uint32_t initialSlots, std::uint32_t growthStepSlots,
                                                      std::uint32_t maximumSlots, std::uint32_t requiredTotalSlots) {
    if (requiredTotalSlots <= arena.slotCapacityCount && arena.vertexStorageBuffer != nullptr) {
        return true;
    }
    if (requiredTotalSlots > maximumSlots) {
        return false;
    }
    const std::uint32_t steppedSlots =
        arena.slotCapacityCount == 0U ? initialSlots : (arena.slotCapacityCount + growthStepSlots);
    const std::uint32_t nextSlotCapacity = std::min(maximumSlots, std::max(steppedSlots, requiredTotalSlots));
    const std::uint32_t nextVertexCapacity = nextSlotCapacity * verticesPerSlot;
    const SDL_GPUBufferCreateInfo createInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ |
                                                        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
                                                    nextVertexCapacity * elementStrideBytes, 0U};
    SDL_GPUBuffer* replacementBuffer = SDL_CreateGPUBuffer(device, &createInformation);
    if (replacementBuffer == nullptr) {
        return false;
    }
    const std::uint32_t preservedBytes = arena.allocatedSlotCount * verticesPerSlot * elementStrideBytes;
    if (arena.vertexStorageBuffer != nullptr && preservedBytes > 0U &&
        !streamer.copyBufferOnGpu(arena.vertexStorageBuffer, replacementBuffer, preservedBytes)) {
        SDL_ReleaseGPUBuffer(device, replacementBuffer);
        return false;
    }
    if (arena.vertexStorageBuffer != nullptr) {
        if (arena.retiredVertexStorageBuffer == nullptr) {
            arena.retiredVertexStorageBuffer = arena.vertexStorageBuffer;
        } else {
            arenaState.deferredReleaseBuffers.push_back(arena.vertexStorageBuffer);
        }
    }
    arena.vertexStorageBuffer = replacementBuffer;
    arena.slotCapacityCount = nextSlotCapacity;
    arena.vertexCapacityCount = nextVertexCapacity;
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
