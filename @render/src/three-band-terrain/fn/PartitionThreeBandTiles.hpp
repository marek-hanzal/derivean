#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "planet-surface/schema/SurfaceChunkBoundsKey.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

// Strictly single-owner band assignment for each culled SurfaceChunkStream leaf tile.
enum class ThreeBandOwner : std::uint8_t {
    BandA = 0U,
    BandB = 1U,
    BandC = 2U,
};

using ThreeBandBoundsKeySet = std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash>;

// Persistent tile-ownership state preserving +/-20% band hysteresis across frames.
struct ThreeBandPartitionState {
    std::unordered_map<SurfaceChunkBoundsKey, ThreeBandOwner, SurfaceChunkBoundsKeyHash> previousOwnerBand;
    std::uint64_t chartIdentityHash = 0U;

    void clear() noexcept {
        previousOwnerBand.clear();
        chartIdentityHash = 0U;
    }
};

// Strictly disjoint per-frame partition of culled SurfaceChunkStream leaves across Band A, Band B, and Band C.
struct ThreeBandPartitionResult {
    std::vector<glm::vec4> bandAChunks;
    std::vector<glm::vec4> bandBChunks;
    std::vector<glm::vec4> bandCChunks;
    ThreeBandBoundsKeySet bandAOwnedKeys;
    ThreeBandBoundsKeySet bandBOwnedKeys;
    ThreeBandBoundsKeySet bandCOwnedKeys;
};

// Runs ONCE per frame on culled SurfaceChunkStream leaves: assigns every (west, north, edge) tile to strictly ONE
// owner band (Band A: 0..1 km, Band B: 1..60 km, Band C: 60..220+ km) using persistent previousOwnerBand +/-20%
// hysteresis (promote = 0.8 * R, demote = 1.2 * R) and exact Band C inner-square alignment when active.
void partitionThreeBandTiles(std::span<const glm::vec4> culledVisibleChunks, glm::dvec2 observerChartMeters,
                             glm::dvec2 horizonRingCenterMeters, double horizonRingInnerHalfExtentMeters,
                             bool horizonRingActive, std::uint64_t chartIdentityHash,
                             ThreeBandPartitionState& stateInOut, ThreeBandPartitionResult& resultOut);

// Collects Band B's effective render candidates for zero-hole progressive handoff: includes all Band B-owned tiles
// PLUS any Band A-owned tiles whose Band A volumetric bricks are not yet atomically resident on the GPU.
void buildBandBCandidatesWithZeroHoleHandoff(const ThreeBandPartitionResult& partitionResult,
                                             const ThreeBandBoundsKeySet& committedBandACoveredKeys,
                                             std::vector<glm::vec4>& effectiveBandBChunksOut);

} // namespace derivean::render::world
