#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::sparseSdf {

struct SparseSdfRingResidentTable {
    std::uint32_t horizontalDimension = 32U;
    std::uint32_t verticalDimension = 24U;
    float brickEdgeMeters = 1.0f;
    std::vector<std::uint32_t> slotByWrappedIndex;
    std::vector<glm::ivec3> coordinateByWrappedIndex;
    std::vector<std::uint8_t> populatedByWrappedIndex;
};

// Pure data state for the deterministic 4-ring toroidal 3D sparse brick pool with a 3-frame CPU free-list eviction
// quarantine preventing in-flight GPU frame overwrites on persistent cycle=false atlas textures.
struct SparseSdfBrickPoolState {
    std::array<SparseSdfRingResidentTable, sparseSdfRingCount> rings{};
    std::array<glm::ivec3, sparseSdfRingCount> ringOrigins{};
    std::array<bool, sparseSdfRingCount> ringInitialized{};
    std::vector<std::uint32_t> freeSlotIndices;
    std::array<std::vector<std::uint32_t>, sparseSdfSlotEvictionQuarantineFrames + 1U> quarantineBuckets{};
    std::array<std::uint64_t, sparseSdfSlotEvictionQuarantineFrames + 1U> quarantineReleaseFrames{};
    std::uint32_t activeAllocatedSlotCount = 0U;
    bool hasPendingProgressiveBricks = false;
    bool warmedUp = false;
    bool initialized = false;
};

} // namespace derivean::render::sparseSdf
