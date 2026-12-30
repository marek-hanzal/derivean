#pragma once

#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/schema/GlobeTileKey.hpp"
#include "globe-tiles/schema/GlobeTileNodeRecord.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

struct GlobeTileAtlasSliceSlot {
    GlobeTileKey key{};
    std::uint64_t lastUsedFrame = 0U;
    float baseElevationMeters = 0.0f;
    float texelSpacingMeters = 1.0f;
    bool occupied = false;
};

struct ResidentGlobeTileMetadata {
    GlobeTileKey key{};
    std::uint32_t sliceIndex = 0U;
    float baseElevationMeters = 0.0f;
    float texelSpacingMeters = 1.0f;
};

[[nodiscard]] inline bool selectAvailableGlobeTileAtlasSlice(
    const GlobeTileKey& key, const std::array<GlobeTileAtlasSliceSlot, globeTileAtlasSliceCapacity>& sliceSlots,
    const std::unordered_map<GlobeTileKey, std::uint32_t, GlobeTileKeyHash>& residentSliceByKey,
    const std::array<bool, globeTileAtlasSliceCapacity>& reservedInBatch, std::uint64_t currentFrame,
    std::uint32_t& sliceIndexOut) noexcept {
    if (key.levelOfDetail == 0U && key.cubeFaceIndex < globeTileCubeFaceCount) {
        if (reservedInBatch[key.cubeFaceIndex]) {
            return false;
        }
        sliceIndexOut = key.cubeFaceIndex;
        return true;
    }
    if (const auto existing = residentSliceByKey.find(key); existing != residentSliceByKey.end()) {
        if (reservedInBatch[existing->second]) {
            return false;
        }
        sliceIndexOut = existing->second;
        return true;
    }
    for (std::uint32_t sliceIndex = globeTileDynamicSliceStartIndex; sliceIndex < globeTileAtlasSliceCapacity;
         ++sliceIndex) {
        if (!sliceSlots[sliceIndex].occupied && !reservedInBatch[sliceIndex]) {
            sliceIndexOut = sliceIndex;
            return true;
        }
    }
    std::uint32_t victimSliceIndex = globeTileAtlasSliceCapacity;
    std::uint64_t oldestFrame = std::numeric_limits<std::uint64_t>::max();
    for (std::uint32_t sliceIndex = globeTileDynamicSliceStartIndex; sliceIndex < globeTileAtlasSliceCapacity;
         ++sliceIndex) {
        const GlobeTileAtlasSliceSlot& candidate = sliceSlots[sliceIndex];
        if (!reservedInBatch[sliceIndex] && candidate.lastUsedFrame < currentFrame &&
            candidate.lastUsedFrame < oldestFrame) {
            oldestFrame = candidate.lastUsedFrame;
            victimSliceIndex = sliceIndex;
        }
    }
    if (victimSliceIndex >= globeTileAtlasSliceCapacity) {
        return false;
    }
    sliceIndexOut = victimSliceIndex;
    return true;
}

[[nodiscard]] inline glm::uvec4 packGlobeTileNodePayload(std::uint32_t sliceIndex, std::uint8_t levelOfDetail,
                                                         float baseElevationMeters, float texelSpacingMeters) noexcept {
    return glm::uvec4{
        sliceIndex,
        static_cast<std::uint32_t>(levelOfDetail),
        std::bit_cast<std::uint32_t>(baseElevationMeters),
        std::bit_cast<std::uint32_t>(texelSpacingMeters),
    };
}

// Rebuilds the compact GPU quadtree node array from resident tiles. Nodes [0..5] are always the 6 level-0 cube faces;
// intermediate pass-through nodes inherit their nearest resident ancestor payload so shader walks never hit holes.
inline void rebuildGlobeTileQuadtreeNodes(std::span<const ResidentGlobeTileMetadata> residentTiles,
                                          std::vector<GlobeTileNodeRecord>& nodesOut) {
    nodesOut.clear();
    nodesOut.resize(globeTileCubeFaceCount, GlobeTileNodeRecord{});

    std::vector<std::size_t> orderedTileIndices;
    orderedTileIndices.reserve(residentTiles.size());
    for (std::size_t tileIndex = 0U; tileIndex < residentTiles.size(); ++tileIndex) {
        const ResidentGlobeTileMetadata& metadata = residentTiles[tileIndex];
        if (metadata.key.cubeFaceIndex < globeTileCubeFaceCount &&
            metadata.key.levelOfDetail <= globeTileMaximumLevelOfDetail) {
            orderedTileIndices.push_back(tileIndex);
        }
    }
    std::sort(orderedTileIndices.begin(), orderedTileIndices.end(),
              [&residentTiles](std::size_t firstIndex, std::size_t secondIndex) noexcept {
                  const ResidentGlobeTileMetadata& first = residentTiles[firstIndex];
                  const ResidentGlobeTileMetadata& second = residentTiles[secondIndex];
                  if (first.key.levelOfDetail != second.key.levelOfDetail) {
                      return first.key.levelOfDetail < second.key.levelOfDetail;
                  }
                  return packGlobeTileKeyBits(first.key) < packGlobeTileKeyBits(second.key);
              });

    for (const std::size_t tileIndex : orderedTileIndices) {
        const ResidentGlobeTileMetadata* metadata = &residentTiles[tileIndex];
        const GlobeTileKey& key = metadata->key;
        const glm::uvec4 payload = packGlobeTileNodePayload(
            metadata->sliceIndex, key.levelOfDetail, metadata->baseElevationMeters, metadata->texelSpacingMeters);
        if (key.levelOfDetail == 0U) {
            nodesOut[key.cubeFaceIndex].sliceLevelBaseAndSpacing = payload;
            continue;
        }
        std::uint32_t currentNodeIndex = key.cubeFaceIndex;
        bool attached = true;
        for (std::uint8_t depth = 0U; depth < key.levelOfDetail; ++depth) {
            const std::uint32_t shift = static_cast<std::uint32_t>(key.levelOfDetail - 1U - depth);
            const std::uint32_t columnBit = (static_cast<std::uint32_t>(key.tileColumn) >> shift) & 1U;
            const std::uint32_t rowBit = (static_cast<std::uint32_t>(key.tileRow) >> shift) & 1U;
            const std::uint32_t quadrantIndex = columnBit | (rowBit << 1U);
            std::uint32_t childNodeIndex = nodesOut[currentNodeIndex].childNodeIndices[quadrantIndex];
            if (childNodeIndex == globeTileInvalidNodeIndex) {
                if (nodesOut.size() >= globeTileMaximumNodes) {
                    attached = false;
                    break;
                }
                childNodeIndex = static_cast<std::uint32_t>(nodesOut.size());
                GlobeTileNodeRecord newNode{};
                newNode.sliceLevelBaseAndSpacing = nodesOut[currentNodeIndex].sliceLevelBaseAndSpacing;
                nodesOut.push_back(newNode);
                nodesOut[currentNodeIndex].childNodeIndices[quadrantIndex] = childNodeIndex;
            }
            currentNodeIndex = childNodeIndex;
        }
        if (attached) {
            nodesOut[currentNodeIndex].sliceLevelBaseAndSpacing = payload;
        }
    }
}

} // namespace derivean::render::world
