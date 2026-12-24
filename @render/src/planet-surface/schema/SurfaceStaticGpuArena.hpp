#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

inline constexpr std::size_t surfaceArenaWallBucketCount = 16U;

struct SurfaceArenaChunkSlot {
    std::uint32_t roofBaseWord = 0U;
    std::uint32_t roofWordCount = 0U;
    std::uint32_t wallBaseWord = 0U;
    std::uint32_t wallWordCount = 0U;
    std::uint32_t wallBucketIndex = 0U;
    std::uint32_t waterSurfaceBaseWord = 0U;
    std::uint32_t waterSurfaceWordCount = 0U;
    std::uint32_t waterVoxelRoofBaseWord = 0U;
    std::uint32_t waterVoxelRoofWordCount = 0U;
    std::uint32_t waterWallBaseWord = 0U;
    std::uint32_t waterWallWordCount = 0U;
    std::uint32_t waterWallBucketIndex = 0U;
    std::uint64_t lastUsedUploadSequence = 0U;
};

struct SurfaceArenaCopyRegion {
    std::uint32_t sourceByteOffset = 0U;
    std::uint32_t destinationByteOffset = 0U;
    std::uint32_t byteCount = 0U;
};

struct SurfaceStaticGpuArenaState {
    std::unordered_map<std::uint64_t, SurfaceArenaChunkSlot> residentSlots;
    std::vector<std::uint32_t> freeHeightfieldSlotWords;
    std::vector<std::uint32_t> freeMixedSlotWords;
    std::vector<std::uint32_t> freeWaterSurfaceSlotWords;
    std::vector<std::uint32_t> freeWaterVoxelRoofSlotWords;
    std::array<std::vector<std::uint32_t>, surfaceArenaWallBucketCount> freeWallBlockSlotWords{};
    std::uint32_t arenaHighWaterWords = 0U;
    std::uint64_t uploadSequence = 0U;
    std::vector<std::uint64_t> lastUploadChunkRevisions;
    std::vector<std::size_t> lastUploadDirtyChunkIndices;
    bool lastUploadWasFullRebuild = false;
    bool hasLastUploadRecord = false;
    bool hasPendingArenaMutation = false;
    bool hasPendingDirectUpload = false;
    bool requiresFullRebuild = false;
};

} // namespace derivean::render::world
