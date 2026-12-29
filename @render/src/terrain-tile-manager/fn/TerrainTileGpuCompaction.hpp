#pragma once

#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "three-band-terrain/schema/BreaklineMeshletGpuVertex.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

using CompiledTilePointer = std::shared_ptr<const CompiledTerrainTile>;

[[nodiscard]] inline std::size_t estimateTileUploadBytes(const CompiledTerrainTile& tile) noexcept {
    std::size_t byteCount = 0U;
    if (tile.hasSolidGeometry) {
        if (tile.key.representationKind == TerrainTileRepresentationKind::VolumetricDualContouring) {
            byteCount += tile.volumetricSolidVertices.size() * sizeof(world::VolumetricTerrainGpuVertex);
            byteCount += tile.volumetricSolidPaddedIndices.size() * sizeof(std::uint16_t);
        } else {
            byteCount += tile.meshletSolidVertices.size() * sizeof(world::BreaklineMeshletGpuVertex);
            byteCount += tile.meshletSolidPaddedIndices.size() * sizeof(std::uint16_t);
            if (tile.hasActiveShellBlock) {
                byteCount += sizeof(engine::breaklineMeshlets::CompiledStratigraphicShellBlock);
            }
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
    for (const auto& [key, slot] : arenaState.residentTiles) {
        if (predicate(slot)) {
            ++count;
        }
    }
    return count;
}

template <typename Predicate>
[[nodiscard]] inline std::vector<CompiledTilePointer> collectPrioritizedExistingArenaTiles(
    const TerrainTileGpuArenaState& arenaState, const TerrainTileCpuCacheMap& tileCache,
    const TerrainTileKeySet& hotTileKeys, Predicate&& predicate) {
    struct RetainedCandidate {
        bool isHot = false;
        std::uint64_t lastUsedFrame = 0U;
        TerrainTileKey key{};
        CompiledTilePointer tile;
    };
    std::vector<RetainedCandidate> candidates;
    candidates.reserve(arenaState.residentTiles.size());
    for (const auto& [key, slot] : arenaState.residentTiles) {
        if (!slot.atomicallyResident || !predicate(slot)) {
            continue;
        }
        const auto cacheIterator = tileCache.find(key);
        if (cacheIterator == tileCache.end() || !cacheIterator->second.tile) {
            continue;
        }
        candidates.push_back(RetainedCandidate{
            .isHot = hotTileKeys.contains(key),
            .lastUsedFrame = slot.lastUsedFrame,
            .key = key,
            .tile = cacheIterator->second.tile,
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
                  return left.key < right.key;
              });
    std::vector<CompiledTilePointer> orderedTiles;
    orderedTiles.reserve(candidates.size());
    for (RetainedCandidate& candidate : candidates) {
        orderedTiles.push_back(std::move(candidate.tile));
    }
    return orderedTiles;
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

inline void recordMeshletSubSlot(const CompiledTerrainTile& tile, std::uint32_t& vertexCursorInOut,
                                 std::uint32_t& indexCursorInOut, std::uint32_t& shellCursorInOut,
                                 TerrainTileGpuSlot::MeshletSolidSlot& slotOut) noexcept {
    slotOut.firstVertex = vertexCursorInOut;
    slotOut.vertexCount = static_cast<std::uint32_t>(tile.meshletSolidVertices.size());
    slotOut.firstIndex = indexCursorInOut;
    slotOut.triangleIndexCount = tile.meshletSolidTriangleIndexCount;
    slotOut.paddedIndexCount = static_cast<std::uint32_t>(tile.meshletSolidPaddedIndices.size());
    slotOut.hasActiveShellBlock = tile.hasActiveShellBlock;
    slotOut.shellBlockIndex = tile.hasActiveShellBlock ? shellCursorInOut : meshletInvalidShellBlockIndex;
    slotOut.resident = true;
    vertexCursorInOut += slotOut.vertexCount;
    indexCursorInOut += slotOut.paddedIndexCount;
    if (tile.hasActiveShellBlock) {
        ++shellCursorInOut;
    }
}

inline void recordFluidSubSlot(const CompiledTerrainTile& tile, std::uint32_t& vertexCursorInOut,
                               TerrainTileGpuSlot::FluidSlot& slotOut) noexcept {
    slotOut.passKind = tile.fluidTile.passKind;
    slotOut.firstVertex = vertexCursorInOut;
    slotOut.vertexCount = static_cast<std::uint32_t>(tile.fluidTile.vertices.size());
    slotOut.resident = true;
    vertexCursorInOut += slotOut.vertexCount;
}

} // namespace derivean::render::terrainTileManager::detail
