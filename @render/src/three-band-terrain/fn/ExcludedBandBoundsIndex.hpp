#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "planet-surface/schema/SurfaceChunkBoundsKey.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::render::world::detail {

// Fast bounding-box and contiguous bounds index for Band A's committed coverage so Band B fallback selection and
// draw-time filtering reject distant tiles in O(1) and guarantee mathematically zero Band A <-> Band B spatial overlap.
struct ExcludedBandBoundsIndex {
    std::vector<SurfaceChunkBoundsKey> boundsList;
    std::int64_t minimumEastMeters = 0;
    std::int64_t maximumEastMeters = 0;
    std::int64_t minimumSouthMeters = 0;
    std::int64_t maximumSouthMeters = 0;

    void clear() noexcept {
        boundsList.clear();
        minimumEastMeters = maximumEastMeters = minimumSouthMeters = maximumSouthMeters = 0;
    }

    void rebuild(const CoveredThreeBandStaticChunkSet& excludedKeys) {
        boundsList.clear();
        if (excludedKeys.empty()) {
            minimumEastMeters = maximumEastMeters = minimumSouthMeters = maximumSouthMeters = 0;
            return;
        }
        boundsList.reserve(excludedKeys.size());
        std::int64_t boundsMinimumEastMeters = std::numeric_limits<std::int64_t>::max();
        std::int64_t boundsMaximumEastMeters = std::numeric_limits<std::int64_t>::min();
        std::int64_t boundsMinimumSouthMeters = std::numeric_limits<std::int64_t>::max();
        std::int64_t boundsMaximumSouthMeters = std::numeric_limits<std::int64_t>::min();
        for (const SurfaceChunkBoundsKey& boundsKey : excludedKeys) {
            if (boundsKey.edgeMeters <= 0) {
                continue;
            }
            boundsList.push_back(boundsKey);
            const std::int64_t westMeters = static_cast<std::int64_t>(boundsKey.westMeters);
            const std::int64_t northMeters = static_cast<std::int64_t>(boundsKey.northMeters);
            const std::int64_t edgeMeters = static_cast<std::int64_t>(boundsKey.edgeMeters);
            boundsMinimumEastMeters = std::min(boundsMinimumEastMeters, westMeters);
            boundsMaximumEastMeters = std::max(boundsMaximumEastMeters, westMeters + edgeMeters);
            boundsMinimumSouthMeters = std::min(boundsMinimumSouthMeters, northMeters);
            boundsMaximumSouthMeters = std::max(boundsMaximumSouthMeters, northMeters + edgeMeters);
        }
        if (boundsList.empty()) {
            minimumEastMeters = maximumEastMeters = minimumSouthMeters = maximumSouthMeters = 0;
            return;
        }
        minimumEastMeters = boundsMinimumEastMeters;
        maximumEastMeters = boundsMaximumEastMeters;
        minimumSouthMeters = boundsMinimumSouthMeters;
        maximumSouthMeters = boundsMaximumSouthMeters;
    }

    [[nodiscard]] bool empty() const noexcept {
        return boundsList.empty();
    }

    [[nodiscard]] bool overlaps(const SurfaceChunkBoundsKey& candidate) const noexcept {
        if (boundsList.empty() || candidate.edgeMeters <= 0) {
            return false;
        }
        const std::int64_t candidateWestMeters = static_cast<std::int64_t>(candidate.westMeters);
        const std::int64_t candidateNorthMeters = static_cast<std::int64_t>(candidate.northMeters);
        const std::int64_t candidateEastEndMeters = candidateWestMeters + static_cast<std::int64_t>(candidate.edgeMeters);
        const std::int64_t candidateSouthEndMeters =
            candidateNorthMeters + static_cast<std::int64_t>(candidate.edgeMeters);
        if (candidateEastEndMeters <= minimumEastMeters || candidateWestMeters >= maximumEastMeters ||
            candidateSouthEndMeters <= minimumSouthMeters || candidateNorthMeters >= maximumSouthMeters) {
            return false;
        }
        for (const SurfaceChunkBoundsKey& excluded : boundsList) {
            const std::int64_t excludedWestMeters = static_cast<std::int64_t>(excluded.westMeters);
            const std::int64_t excludedNorthMeters = static_cast<std::int64_t>(excluded.northMeters);
            const std::int64_t excludedEastEndMeters =
                excludedWestMeters + static_cast<std::int64_t>(excluded.edgeMeters);
            const std::int64_t excludedSouthEndMeters =
                excludedNorthMeters + static_cast<std::int64_t>(excluded.edgeMeters);
            if (candidateWestMeters < excludedEastEndMeters && candidateEastEndMeters > excludedWestMeters &&
                candidateNorthMeters < excludedSouthEndMeters && candidateSouthEndMeters > excludedNorthMeters) {
                return true;
            }
        }
        return false;
    }
};

[[nodiscard]] inline std::int32_t snapBandBQuadtreeCoordinateDown(std::int32_t coordinateMeters,
                                                                  std::int32_t edgeMeters) noexcept {
    const std::int32_t remainderMeters = coordinateMeters % edgeMeters;
    return coordinateMeters - remainderMeters - (remainderMeters < 0 ? edgeMeters : 0);
}

[[nodiscard]] inline SurfaceChunkBoundsKey makeBandBParentBoundsKey(const SurfaceChunkBoundsKey& boundsKey) noexcept {
    const std::int32_t parentEdgeMeters = boundsKey.edgeMeters * 2;
    return SurfaceChunkBoundsKey{
        .westMeters = snapBandBQuadtreeCoordinateDown(boundsKey.westMeters, parentEdgeMeters),
        .northMeters = snapBandBQuadtreeCoordinateDown(boundsKey.northMeters, parentEdgeMeters),
        .edgeMeters = parentEdgeMeters,
    };
}

[[nodiscard]] inline bool overlapsUpperBandKeys(const SurfaceChunkBoundsKey& candidate,
                                                const CoveredThreeBandStaticChunkSet& excludedUpperBandKeys) noexcept {
    if (excludedUpperBandKeys.empty() || candidate.edgeMeters <= 0) {
        return false;
    }
    if (excludedUpperBandKeys.contains(candidate)) {
        return true;
    }
    const std::int32_t maximumEdgeMeters = static_cast<std::int32_t>(bandBMaximumChunkEdgeMeters);
    for (std::int32_t ancestorEdgeMeters = candidate.edgeMeters * 2;
         ancestorEdgeMeters > 0 && ancestorEdgeMeters <= maximumEdgeMeters; ancestorEdgeMeters *= 2) {
        const SurfaceChunkBoundsKey ancestorKey{
            snapBandBQuadtreeCoordinateDown(candidate.westMeters, ancestorEdgeMeters),
            snapBandBQuadtreeCoordinateDown(candidate.northMeters, ancestorEdgeMeters),
            ancestorEdgeMeters,
        };
        if (excludedUpperBandKeys.contains(ancestorKey)) {
            return true;
        }
    }
    const std::int32_t minimumEdgeMeters = static_cast<std::int32_t>(bandBMinimumChunkEdgeMeters);
    if (candidate.edgeMeters >= minimumEdgeMeters * 2) {
        const std::int32_t childEdgeMeters = candidate.edgeMeters / 2;
        const std::array<SurfaceChunkBoundsKey, 4U> childBounds{{
            {candidate.westMeters, candidate.northMeters, childEdgeMeters},
            {candidate.westMeters + childEdgeMeters, candidate.northMeters, childEdgeMeters},
            {candidate.westMeters, candidate.northMeters + childEdgeMeters, childEdgeMeters},
            {candidate.westMeters + childEdgeMeters, candidate.northMeters + childEdgeMeters, childEdgeMeters},
        }};
        for (const SurfaceChunkBoundsKey& childKey : childBounds) {
            if (excludedUpperBandKeys.contains(childKey)) {
                return true;
            }
        }
    }
    return false;
}

inline void populateFilteredBandBCoveredStaticChunkKeys(std::span<const BandBMeshletTileKey> keySequence,
                                                        const ExcludedBandBoundsIndex& excludedLowerBandIndex,
                                                        const CoveredThreeBandStaticChunkSet& excludedUpperBandKeys,
                                                        CoveredThreeBandStaticChunkSet& coveredKeysOut) {
    coveredKeysOut.clear();
    for (const BandBMeshletTileKey& tileKey : keySequence) {
        if (!excludedLowerBandIndex.overlaps(tileKey.boundsKey) &&
            !excludedUpperBandKeys.contains(tileKey.boundsKey)) {
            coveredKeysOut.insert(tileKey.boundsKey);
        }
    }
}

} // namespace derivean::render::world::detail
