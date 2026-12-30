#include "terrain-tile-manager/fn/TerrainTileSolidGpuArenas.hpp"

#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::render::terrainTileManager::detail {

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

} // namespace derivean::render::terrainTileManager::detail
