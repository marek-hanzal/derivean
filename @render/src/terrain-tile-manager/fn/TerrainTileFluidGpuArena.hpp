#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuBufferTransfer.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuCompaction.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <span>
#include <unordered_map>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] inline bool stageFluidTilesIntoFixedSlotArena(
    SDL_GPUDevice* device, CoalescedGpuUploadStreamer& streamer, TerrainTileGpuArenaState& arenaState,
    TerrainTileGpuArenaState::FluidVertexArena& arena, archetypeFluid::ArchetypeFluidPassKind passKind,
    std::span<const CompiledTilePointer> incomingTiles, const TerrainTileBoundsSet& incomingBounds,
    const TerrainTileBoundsSet& hotBounds,
    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::FluidSlot, TerrainTileBoundsKeyHash>& stagedSlotsOut) {
    if (incomingTiles.empty()) {
        return true;
    }
    snapshotFixedSlotArenaBeforeMutation(arena);
    constexpr std::uint32_t verticesPerSlot = archetypeFluid::archetypeFluidVertexCountPerTile;
    constexpr auto vertexStrideBytes = static_cast<std::uint32_t>(sizeof(archetypeFluid::ArchetypeFluidGpuVertex));
    constexpr auto maximumSlots = static_cast<std::uint32_t>(fluidMaximumResidentTiles);
    if (incomingTiles.size() > arena.freeSlotIndices.size()) {
        const auto additionalNeeded = static_cast<std::uint32_t>(incomingTiles.size() - arena.freeSlotIndices.size());
        const std::uint32_t preallocatedTarget = std::min(maximumSlots, arena.allocatedSlotCount + additionalNeeded);
        if (preallocatedTarget > arena.slotCapacityCount &&
            !growFixedSlotGpuArenaBuffer(device, streamer, arenaState, arena, verticesPerSlot, vertexStrideBytes,
                                         fluidInitialSlotCapacity, fluidSlotGrowthStep, maximumSlots,
                                         preallocatedTarget)) {
            return false;
        }
    }

    for (const CompiledTilePointer& tile : incomingTiles) {
        if (tile->fluidTile.vertices.size() != verticesPerSlot) {
            return false;
        }
        std::uint32_t slotIndex = 0U;
        if (!arena.freeSlotIndices.empty()) {
            slotIndex = arena.freeSlotIndices.back();
            arena.freeSlotIndices.pop_back();
        } else if (arena.allocatedSlotCount < maximumSlots) {
            if (!growFixedSlotGpuArenaBuffer(device, streamer, arenaState, arena, verticesPerSlot, vertexStrideBytes,
                                             fluidInitialSlotCapacity, fluidSlotGrowthStep, maximumSlots,
                                             arena.allocatedSlotCount + 1U)) {
                return false;
            }
            slotIndex = arena.allocatedSlotCount++;
        } else {
            if (!evictOneLeastRecentlyUsedArenaTile(arenaState, incomingBounds, hotBounds,
                                                    [passKind](const TerrainTileGpuSlot& slot) noexcept {
                                                        return slot.fluidSlot.resident &&
                                                               slot.fluidSlot.passKind == passKind;
                                                    }) ||
                arena.freeSlotIndices.empty()) {
                return false;
            }
            slotIndex = arena.freeSlotIndices.back();
            arena.freeSlotIndices.pop_back();
        }

        const std::uint32_t firstVertex = slotIndex * verticesPerSlot;
        if (!streamer.stageUpload(arena.vertexStorageBuffer, firstVertex * vertexStrideBytes,
                                  tile->fluidTile.vertices.data(), verticesPerSlot * vertexStrideBytes)) {
            return false;
        }
        stagedSlotsOut[tile->boundsKey] = TerrainTileGpuSlot::FluidSlot{
            .passKind = passKind,
            .firstVertex = firstVertex,
            .vertexCount = verticesPerSlot,
            .resident = true,
        };
    }
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
