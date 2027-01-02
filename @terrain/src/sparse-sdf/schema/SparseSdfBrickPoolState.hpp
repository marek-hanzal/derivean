#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "spatial-layout/schema/CompactMorton3DLayoutDescriptor.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::terrain::sparseSdf {

struct SparseSdfRingResidentTable {
    std::uint32_t horizontalDimension = 32U;
    std::uint32_t verticalDimension = 24U;
    std::uint32_t wrapHorizontalDimension = 32U;
    std::uint32_t wrapVerticalDimension = 32U;
    spatialLayout::CompactMorton3DLayoutDescriptor wrappedMicroBrickMortonLayout{};
    float brickEdgeMeters = 1.0f;
    std::vector<std::uint32_t> slotByWrappedIndex;
    std::vector<glm::ivec3> coordinateByWrappedIndex;
    std::vector<std::uint8_t> populatedByWrappedIndex;
    std::vector<std::uint8_t> dirtyIndirectionMarks;
    std::vector<std::uint32_t> dirtyWrappedIndices;
};

struct PendingSparseSdfBrickCandidate {
    glm::ivec3 brickCoordinate{0, 0, 0};
    std::uint32_t wrappedFlatIndex = 0U;
    double priorityScore = 0.0;
};

struct ActiveSparseSdfBrickRecord {
    glm::ivec3 brickCoordinate{0, 0, 0};
    std::uint32_t slotIndex = 0U;
    std::uint32_t ringIndex = 0U;
    std::uint32_t wrappedFlatIndex = 0U;
    float brickEdgeMeters = 1.0f;
};

inline constexpr std::uint32_t sparseSdfInvalidActiveBrickIndex = 0xFFFFFFFFU;

// Pure data state for the deterministic 4-ring toroidal 3D sparse brick pool with a 3-frame CPU free-list eviction
// quarantine preventing in-flight GPU frame overwrites on persistent cycle=false atlas textures, plus an
// O(1)-maintained dense active-brick table avoiding 131k-slot full scans during surfel collection and Band A proximity
// gating.
struct SparseSdfBrickPoolState {
    std::array<SparseSdfRingResidentTable, sparseSdfRingCount> rings{};
    std::array<glm::ivec3, sparseSdfRingCount> ringOrigins{};
    std::array<bool, sparseSdfRingCount> ringInitialized{};
    std::array<bool, sparseSdfRingCount> ringHasPendingBricks{};
    std::vector<std::uint32_t> freeSlotIndices;
    std::array<std::vector<std::uint32_t>, sparseSdfSlotEvictionQuarantineFrames + 1U> quarantineBuckets{};
    std::array<std::uint64_t, sparseSdfSlotEvictionQuarantineFrames + 1U> quarantineReleaseFrames{};
    std::vector<ActiveSparseSdfBrickRecord> activeBricks;
    std::vector<std::uint32_t> activeBrickIndexBySlot;
    std::vector<PendingSparseSdfBrickCandidate> scratchPendingRingCandidates;
    std::uint32_t activeAllocatedSlotCount = 0U;
    float activeBricksMinimumElevationMeters = -1.0e6f;
    float activeBricksMaximumElevationMeters = 1.0e6f;
    float minimumDistanceToActiveBrickMeters = 1.0e6f;
    glm::vec3 lastPlannedObserverChartMeters{0.0f, 0.0f, 0.0f};
    bool hasLastPlannedObserverSnapshot = false;
    bool hasPendingProgressiveBricks = false;
    bool hasPendingRingThreeBricks = false;
    bool ringThreeWarmedUp = false;
    bool warmedUp = false;
    bool initialized = false;
};

} // namespace derivean::terrain::sparseSdf
