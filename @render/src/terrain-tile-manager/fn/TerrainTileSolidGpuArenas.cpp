#include "terrain-tile-manager/fn/TerrainTileSolidGpuArenas.hpp"

#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>

namespace derivean::render::terrainTileManager::detail {
namespace {

[[nodiscard]] bool growVolumetricGpuBuffer(SDL_GPUDevice* device, CoalescedGpuUploadStreamer& streamer,
                                           TerrainTileGpuArenaState& arenaState, SDL_GPUBufferUsageFlags usageFlags,
                                           std::uint32_t elementStrideBytes, std::uint32_t requiredElements,
                                           std::uint32_t initialElements, std::uint32_t maximumElements,
                                           std::uint32_t highWaterElements, SDL_GPUBuffer*& activeBufferInOut,
                                           SDL_GPUBuffer*& retiredBufferInOut, std::uint32_t& capacityElementsInOut) {
    if (activeBufferInOut != nullptr && capacityElementsInOut >= requiredElements) {
        return true;
    }
    if (requiredElements > maximumElements) {
        return false;
    }
    const std::uint32_t targetElements =
        std::min(maximumElements, std::bit_ceil(std::max(requiredElements, initialElements)));
    const SDL_GPUBufferCreateInfo createInformation{usageFlags, targetElements * elementStrideBytes, 0U};
    SDL_GPUBuffer* replacement = SDL_CreateGPUBuffer(device, &createInformation);
    if (replacement == nullptr) {
        return false;
    }
    const std::uint32_t preservedBytes = highWaterElements * elementStrideBytes;
    if (activeBufferInOut != nullptr && preservedBytes > 0U &&
        !streamer.copyBufferOnGpu(activeBufferInOut, replacement, preservedBytes)) {
        SDL_ReleaseGPUBuffer(device, replacement);
        return false;
    }
    if (activeBufferInOut != nullptr) {
        if (retiredBufferInOut == nullptr) {
            retiredBufferInOut = activeBufferInOut;
        } else {
            arenaState.deferredReleaseBuffers.push_back(activeBufferInOut);
        }
    }
    activeBufferInOut = replacement;
    capacityElementsInOut = targetElements;
    return true;
}

} // namespace

bool stageCdlodTilesIntoFixedSlotArena(SDL_GPUDevice* device, CoalescedGpuUploadStreamer& streamer,
                                       TerrainTileGpuArenaState& arenaState,
                                       std::span<const CompiledTilePointer> incomingTiles,
                                       const TerrainTileBoundsSet& incomingBounds,
                                       const TerrainTileBoundsSet& hotBounds,
                                       std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::CdlodSolidSlot,
                                                          TerrainTileBoundsKeyHash>& stagedSlotsOut) {
    if (incomingTiles.empty()) {
        return true;
    }
    auto& arena = arenaState.cdlodArena;
    snapshotFixedSlotArenaBeforeMutation(arena);
    constexpr auto vertexStrideBytes = static_cast<std::uint32_t>(sizeof(CdlodTerrainGpuVertex));
    constexpr auto maximumSlots = static_cast<std::uint32_t>(cdlodSolidMaximumResidentTiles);
    if (incomingTiles.size() > arena.freeSlotIndices.size()) {
        const auto additionalNeeded = static_cast<std::uint32_t>(incomingTiles.size() - arena.freeSlotIndices.size());
        const std::uint32_t preallocatedTarget = std::min(maximumSlots, arena.allocatedSlotCount + additionalNeeded);
        if (preallocatedTarget > arena.slotCapacityCount &&
            !growFixedSlotGpuArenaBuffer(device, streamer, arenaState, arena, cdlodTileVertexCount, vertexStrideBytes,
                                         cdlodSolidInitialSlotCapacity, cdlodSolidSlotGrowthStep, maximumSlots,
                                         preallocatedTarget)) {
            return false;
        }
    }

    for (const CompiledTilePointer& tile : incomingTiles) {
        if (tile->cdlodSolidVertices.size() != cdlodTileVertexCount) {
            return false;
        }
        std::uint32_t slotIndex = 0U;
        if (!arena.freeSlotIndices.empty()) {
            slotIndex = arena.freeSlotIndices.back();
            arena.freeSlotIndices.pop_back();
        } else if (arena.allocatedSlotCount < maximumSlots) {
            if (!growFixedSlotGpuArenaBuffer(device, streamer, arenaState, arena, cdlodTileVertexCount,
                                             vertexStrideBytes, cdlodSolidInitialSlotCapacity, cdlodSolidSlotGrowthStep,
                                             maximumSlots, arena.allocatedSlotCount + 1U)) {
                return false;
            }
            slotIndex = arena.allocatedSlotCount++;
        } else {
            if (!evictOneLeastRecentlyUsedArenaTile(arenaState, incomingBounds, hotBounds,
                                                    [](const TerrainTileGpuSlot& slot) noexcept {
                                                        return slot.cdlodSolidSlot.resident;
                                                    }) ||
                arena.freeSlotIndices.empty()) {
                return false;
            }
            slotIndex = arena.freeSlotIndices.back();
            arena.freeSlotIndices.pop_back();
        }

        const std::uint32_t firstVertex = slotIndex * cdlodTileVertexCount;
        if (!streamer.stageUpload(arena.vertexStorageBuffer, firstVertex * vertexStrideBytes,
                                  tile->cdlodSolidVertices.data(), cdlodTileVertexCount * vertexStrideBytes)) {
            return false;
        }
        stagedSlotsOut[tile->boundsKey] = TerrainTileGpuSlot::CdlodSolidSlot{
            .firstVertex = firstVertex,
            .vertexCount = cdlodTileVertexCount,
            .resident = true,
        };
    }
    return true;
}

bool stageVolumetricTilesIntoFreeRangeArena(
    SDL_GPUDevice* device, CoalescedGpuUploadStreamer& streamer, TerrainTileGpuArenaState& arenaState,
    std::span<const CompiledTilePointer> incomingTiles, const TerrainTileBoundsSet& incomingBounds,
    const TerrainTileBoundsSet& hotBounds,
    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::VolumetricSolidSlot, TerrainTileBoundsKeyHash>&
        stagedSlotsOut) {
    if (incomingTiles.empty()) {
        return true;
    }
    auto& arena = arenaState.volumetricArena;
    snapshotVolumetricArenaBeforeMutation(arena);
    constexpr auto vertexStrideBytes = static_cast<std::uint32_t>(sizeof(world::VolumetricTerrainGpuVertex));
    constexpr auto indexStrideBytes = static_cast<std::uint32_t>(sizeof(std::uint16_t));

    for (const CompiledTilePointer& tile : incomingTiles) {
        const auto vertexCount = static_cast<std::uint32_t>(tile->volumetricSolidVertices.size());
        const auto indexCount = static_cast<std::uint32_t>(tile->volumetricSolidPaddedIndices.size());
        if (vertexCount == 0U || indexCount == 0U) {
            continue;
        }

        std::uint32_t firstVertex = 0U;
        while (!tryAcquireFreeElementRange(arena.freeVertexRanges, vertexCount, firstVertex)) {
            if (static_cast<std::uint64_t>(arena.vertexHighWaterCount) + vertexCount <=
                volumetricSolidMaximumVertexCapacity) {
                if (!growVolumetricGpuBuffer(device, streamer, arenaState,
                                             SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ |
                                                 SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
                                             vertexStrideBytes, arena.vertexHighWaterCount + vertexCount,
                                             volumetricSolidInitialVertexCapacity, volumetricSolidMaximumVertexCapacity,
                                             arena.vertexHighWaterCount, arena.vertexStorageBuffer,
                                             arena.retiredVertexStorageBuffer, arena.vertexCapacityCount)) {
                    return false;
                }
                firstVertex = arena.vertexHighWaterCount;
                arena.vertexHighWaterCount += vertexCount;
                break;
            }
            if (!evictOneLeastRecentlyUsedArenaTile(arenaState, incomingBounds, hotBounds,
                                                    [](const TerrainTileGpuSlot& slot) noexcept {
                                                        return slot.volumetricSolidSlot.resident;
                                                    })) {
                return false;
            }
        }

        std::uint32_t firstIndex = 0U;
        while (!tryAcquireFreeElementRange(arena.freeIndexRanges, indexCount, firstIndex)) {
            if (static_cast<std::uint64_t>(arena.indexHighWaterCount) + indexCount <=
                volumetricSolidMaximumIndexCapacity) {
                if (!growVolumetricGpuBuffer(device, streamer, arenaState,
                                             SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
                                             indexStrideBytes, arena.indexHighWaterCount + indexCount,
                                             volumetricSolidInitialIndexCapacity, volumetricSolidMaximumIndexCapacity,
                                             arena.indexHighWaterCount, arena.indexBuffer, arena.retiredIndexBuffer,
                                             arena.indexCapacityCount)) {
                    return false;
                }
                firstIndex = arena.indexHighWaterCount;
                arena.indexHighWaterCount += indexCount;
                break;
            }
            if (!evictOneLeastRecentlyUsedArenaTile(arenaState, incomingBounds, hotBounds,
                                                    [](const TerrainTileGpuSlot& slot) noexcept {
                                                        return slot.volumetricSolidSlot.resident;
                                                    })) {
                return false;
            }
        }

        if (!streamer.stageUpload(arena.vertexStorageBuffer, firstVertex * vertexStrideBytes,
                                  tile->volumetricSolidVertices.data(), vertexCount * vertexStrideBytes) ||
            !streamer.stageUpload(arena.indexBuffer, firstIndex * indexStrideBytes,
                                  tile->volumetricSolidPaddedIndices.data(), indexCount * indexStrideBytes)) {
            return false;
        }
        stagedSlotsOut[tile->boundsKey] = TerrainTileGpuSlot::VolumetricSolidSlot{
            .firstVertex = firstVertex,
            .vertexCount = vertexCount,
            .firstIndex = firstIndex,
            .paddedIndexCount = indexCount,
            .subDraws = tile->volumetricSolidSubDraws,
            .resident = true,
        };
    }
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
