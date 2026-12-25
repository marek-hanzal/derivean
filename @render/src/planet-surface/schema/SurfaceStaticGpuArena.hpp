#pragma once

#include "planet-surface/schema/SurfaceUploadedChunkSignature.hpp"

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

struct SurfaceArenaChunkSlot {
    std::uint32_t roofBaseWord = 0U;
    std::uint32_t roofWordCount = 0U;
    std::uint32_t waterSurfaceBaseWord = 0U;
    std::uint32_t waterSurfaceWordCount = 0U;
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
    std::vector<std::uint32_t> freeWaterSurfaceSlotWords;
    std::uint32_t arenaHighWaterWords = 0U;
    std::uint64_t uploadSequence = 0U;
    std::uint64_t totalFullRebuildCount = 0U;
    std::uint64_t totalAllocatedSlotCount = 0U;
    std::uint64_t emergencyReclamationCount = 0U;
    std::vector<SurfaceUploadedChunkSignature> lastUploadChunkSignatures;
    std::vector<std::size_t> lastUploadDirtyChunkIndices;
    bool lastUploadWasFullRebuild = false;
    bool hasLastUploadRecord = false;
    bool hasPendingArenaMutation = false;
    bool hasPendingDirectUpload = false;
    bool requiresFullRebuild = false;
};

} // namespace derivean::render::world
