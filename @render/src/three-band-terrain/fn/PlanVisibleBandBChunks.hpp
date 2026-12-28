#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <tuple>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

using CoveredThreeBandStaticChunkSet = std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash>;

// Planetary and tangent-chart revision signature shared by Band B and Band C caches.
struct ThreeBandFrameIdentity {
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::uint64_t landingGeneration = 0U;
    glm::dvec3 chartUp{0.0};
    glm::dvec3 chartEast{0.0};
    double planetRadiusMeters = 0.0;
    bool initialized = false;

    [[nodiscard]] bool operator==(const ThreeBandFrameIdentity&) const noexcept = default;
};

[[nodiscard]] inline ThreeBandFrameIdentity makeThreeBandFrameIdentity(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    std::uint64_t landingGeneration) noexcept {
    return ThreeBandFrameIdentity{
        .planetSeed = planetary.planetSeed,
        .sourceRunIdentity = planetary.sourceRunIdentity,
        .sourceMatterRevision = planetary.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = planetary.sourceCrustalSurfaceRevision,
        .landingGeneration = landingGeneration,
        .chartUp = explorer.up,
        .chartEast = explorer.east,
        .planetRadiusMeters = planetRadiusMeters,
        .initialized = true,
    };
}

struct PlannedBandBMeshletChunk {
    BandBMeshletTileKey key{};
    double distanceMeters = 0.0;
};

inline void planVisibleBandBMeshletChunks(std::span<const glm::vec4> candidateStaticChunks,
                                          std::span<const SurfaceChunkCacheKey> staticFallbackAncestors,
                                          const CoveredThreeBandStaticChunkSet& excludedLowerBandKeys,
                                          const CoveredThreeBandStaticChunkSet& excludedUpperBandKeys,
                                          glm::dvec2 observerChartMeters, glm::dvec2 horizonRingCenterMeters,
                                          bool horizonRingActive,
                                          std::vector<PlannedBandBMeshletChunk>& plannedChunksOut) {
    plannedChunksOut.clear();
    plannedChunksOut.reserve(candidateStaticChunks.size());
    const glm::dvec2 referenceCenter = horizonRingActive ? horizonRingCenterMeters : observerChartMeters;

    for (const glm::vec4& chunkHeader : candidateStaticChunks) {
        const auto edgeMeters = static_cast<std::int32_t>(std::lround(chunkHeader.z));
        if (edgeMeters < static_cast<std::int32_t>(bandBMinimumChunkEdgeMeters) ||
            edgeMeters > static_cast<std::int32_t>(bandBMaximumChunkEdgeMeters) ||
            surfaceChunkCoveredByFallbackAncestors(chunkHeader, staticFallbackAncestors)) {
            continue;
        }
        const auto westMeters = static_cast<std::int32_t>(std::lround(chunkHeader.x));
        const auto northMeters = static_cast<std::int32_t>(std::lround(chunkHeader.y));
        const SurfaceChunkBoundsKey boundsKey{westMeters, northMeters, edgeMeters};
        if (excludedLowerBandKeys.contains(boundsKey) || excludedUpperBandKeys.contains(boundsKey)) {
            continue;
        }
        const double minimumEast = static_cast<double>(westMeters);
        const double maximumEast = minimumEast + static_cast<double>(edgeMeters);
        const double minimumSouth = static_cast<double>(northMeters);
        const double maximumSouth = minimumSouth + static_cast<double>(edgeMeters);
        const double distanceMeters = computeHorizontalChunkDistanceMeters(observerChartMeters, minimumEast,
                                                                           maximumEast, minimumSouth, maximumSouth);
        if (distanceMeters < bandBMinimumDistanceMeters &&
            edgeMeters <=
                static_cast<std::int32_t>(engine::surfaceVolumetricTerrain::volumetricMaximumBrickEdgeMeters)) {
            continue;
        }
        const double maximumChebyshevMeters =
            std::max({std::abs(minimumEast - referenceCenter.x), std::abs(maximumEast - referenceCenter.x),
                      std::abs(minimumSouth - referenceCenter.y), std::abs(maximumSouth - referenceCenter.y)});
        if (maximumChebyshevMeters > bandBMaximumHalfExtentMeters + 0.5) {
            continue;
        }
        const auto coarseEdgesMask =
            static_cast<std::uint8_t>(static_cast<unsigned>(std::lround(chunkHeader.w)) & 0x0FU);
        plannedChunksOut.push_back(PlannedBandBMeshletChunk{{boundsKey, coarseEdgesMask}, distanceMeters});
    }

    std::sort(plannedChunksOut.begin(), plannedChunksOut.end(),
              [](const PlannedBandBMeshletChunk& left, const PlannedBandBMeshletChunk& right) noexcept {
                  if (left.distanceMeters != right.distanceMeters) {
                      return left.distanceMeters < right.distanceMeters;
                  }
                  return std::tie(left.key.boundsKey.edgeMeters, left.key.boundsKey.northMeters,
                                  left.key.boundsKey.westMeters, left.key.coarseEdgesMask) <
                         std::tie(right.key.boundsKey.edgeMeters, right.key.boundsKey.northMeters,
                                  right.key.boundsKey.westMeters, right.key.coarseEdgesMask);
              });
}

inline void collectBandCCoveredStaticChunkKeys(std::span<const glm::vec4> candidateStaticChunks,
                                               glm::dvec2 activeRingCenterMeters, bool hasDrawableRing,
                                               CoveredThreeBandStaticChunkSet& coveredKeysOut) {
    coveredKeysOut.clear();
    if (!hasDrawableRing) {
        return;
    }
    for (const glm::vec4& chunkHeader : candidateStaticChunks) {
        const auto westMeters = static_cast<std::int32_t>(std::lround(chunkHeader.x));
        const auto northMeters = static_cast<std::int32_t>(std::lround(chunkHeader.y));
        const auto edgeMeters = static_cast<std::int32_t>(std::lround(chunkHeader.z));
        if (edgeMeters <= 0) {
            continue;
        }
        const double minimumEast = static_cast<double>(westMeters) - activeRingCenterMeters.x;
        const double maximumEast = minimumEast + static_cast<double>(edgeMeters);
        const double minimumSouth = static_cast<double>(northMeters) - activeRingCenterMeters.y;
        const double maximumSouth = minimumSouth + static_cast<double>(edgeMeters);
        const double maximumChebyshev =
            std::max({std::abs(minimumEast), std::abs(maximumEast), std::abs(minimumSouth), std::abs(maximumSouth)});
        if (maximumChebyshev > bandCOuterHalfExtentMeters + 0.5) {
            continue;
        }
        const bool strictlyOutsideInnerSquare =
            (maximumEast <= -bandCInnerHalfExtentMeters + 0.5) || (minimumEast >= bandCInnerHalfExtentMeters - 0.5) ||
            (maximumSouth <= -bandCInnerHalfExtentMeters + 0.5) || (minimumSouth >= bandCInnerHalfExtentMeters - 0.5);
        if (strictlyOutsideInnerSquare) {
            coveredKeysOut.insert(SurfaceChunkBoundsKey{westMeters, northMeters, edgeMeters});
        }
    }
}

} // namespace derivean::render::world
