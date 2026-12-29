#pragma once

#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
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

template <typename Predicate>
[[nodiscard]] inline std::size_t countResidentArenaTiles(const TerrainTileGpuArenaState& arenaState,
                                                         Predicate&& predicate) noexcept {
    std::size_t count = 0U;
    for (const auto& [boundsKey, slot] : arenaState.residentTiles) {
        if (predicate(slot)) {
            ++count;
        }
    }
    return count;
}

template <typename Predicate>
[[nodiscard]] inline std::vector<CompiledTilePointer> collectPrioritizedExistingArenaTiles(
    const TerrainTileGpuArenaState& arenaState, const TerrainTileBoundsSet& incomingBounds,
    const TerrainTileBoundsSet& hotBounds, Predicate&& predicate) {
    struct RetainedCandidate {
        bool isHot = false;
        std::uint64_t lastUsedFrame = 0U;
        TerrainTileBoundsKey boundsKey{};
        CompiledTilePointer tile;
    };

    std::vector<RetainedCandidate> candidates;
    candidates.reserve(arenaState.residentTiles.size());
    for (const auto& [boundsKey, slot] : arenaState.residentTiles) {
        if (!slot.atomicallyResident || !predicate(slot) || incomingBounds.contains(boundsKey)) {
            continue;
        }
        const auto payloadIterator = arenaState.residentTilePayloads.find(boundsKey);
        if (payloadIterator == arenaState.residentTilePayloads.end() || !payloadIterator->second) {
            continue;
        }
        candidates.push_back(RetainedCandidate{
            .isHot = hotBounds.contains(boundsKey),
            .lastUsedFrame = slot.lastUsedFrame,
            .boundsKey = boundsKey,
            .tile = payloadIterator->second,
        });
    }
    std::sort(candidates.begin(), candidates.end(),
              [](const RetainedCandidate& left, const RetainedCandidate& right) noexcept {
                  if (left.isHot != right.isHot) {
                      return left.isHot > right.isHot;
                  }
                  if (left.lastUsedFrame != right.lastUsedFrame) {
                      return left.lastUsedFrame > right.lastUsedFrame;
                  }
                  return left.boundsKey < right.boundsKey;
              });
    std::vector<CompiledTilePointer> orderedTiles;
    orderedTiles.reserve(candidates.size());
    for (RetainedCandidate& candidate : candidates) {
        orderedTiles.push_back(std::move(candidate.tile));
    }
    return orderedTiles;
}

inline void recordCdlodSubSlot(const CompiledTerrainTile& tile, std::uint32_t& vertexCursorInOut,
                               TerrainTileGpuSlot::CdlodSolidSlot& slotOut) noexcept {
    slotOut.firstVertex = vertexCursorInOut;
    slotOut.vertexCount = static_cast<std::uint32_t>(tile.cdlodSolidVertices.size());
    slotOut.resident = true;
    vertexCursorInOut += slotOut.vertexCount;
}

inline void recordVolumetricSubSlot(const CompiledTerrainTile& tile, std::uint32_t& vertexCursorInOut,
                                    std::uint32_t& indexCursorInOut, TerrainTileGpuSlot::VolumetricSolidSlot& slotOut) {
    slotOut.firstVertex = vertexCursorInOut;
    slotOut.vertexCount = static_cast<std::uint32_t>(tile.volumetricSolidVertices.size());
    slotOut.firstIndex = indexCursorInOut;
    slotOut.paddedIndexCount = static_cast<std::uint32_t>(tile.volumetricSolidPaddedIndices.size());
    slotOut.subDraws = tile.volumetricSolidSubDraws;
    slotOut.resident = true;
    vertexCursorInOut += slotOut.vertexCount;
    indexCursorInOut += slotOut.paddedIndexCount;
}

inline void recordFluidSubSlot(const CompiledTerrainTile& tile, std::uint32_t& vertexCursorInOut,
                               TerrainTileGpuSlot::FluidSlot& slotOut) noexcept {
    slotOut.passKind = tile.fluidTile.passKind;
    slotOut.firstVertex = vertexCursorInOut;
    slotOut.vertexCount = static_cast<std::uint32_t>(tile.fluidTile.vertices.size());
    slotOut.resident = true;
    vertexCursorInOut += slotOut.vertexCount;
}

template <typename ArenaState, typename EvictPredicate, typename RecordStagedSlot, typename RecordResidentSlot>
inline void finalizeCompactedVertexOnlyArenaState(
    TerrainTileGpuArenaState& arenaState, ArenaState& arena, std::span<const CompiledTilePointer> compactedBatch,
    std::size_t incomingCount, std::size_t batchBytes, EvictPredicate&& shouldEvictEntry,
    RecordStagedSlot&& recordStagedSlot, RecordResidentSlot&& recordResidentSlot, std::size_t& uploadedBytesInOut) {
    std::erase_if(arenaState.residentTiles, shouldEvictEntry);
    std::erase_if(arenaState.residentTilePayloads, [&](const auto& entry) noexcept {
        return !arenaState.residentTiles.contains(entry.first);
    });
    arena.vertexHighWaterCount = 0U;
    for (std::size_t index = 0U; index < compactedBatch.size(); ++index) {
        const auto& tile = compactedBatch[index];
        if (index < incomingCount) {
            recordStagedSlot(*tile, arena.vertexHighWaterCount);
        } else if (const auto residentIterator = arenaState.residentTiles.find(tile->boundsKey);
                   residentIterator != arenaState.residentTiles.end()) {
            recordResidentSlot(*tile, arena.vertexHighWaterCount, residentIterator->second);
        }
    }
    arena.hasPendingFullRebuild = true;
    arena.hasPendingIncrementalUpload = arena.requiresFullRebuild = false;
    uploadedBytesInOut += batchBytes;
}

} // namespace derivean::render::terrainTileManager::detail
