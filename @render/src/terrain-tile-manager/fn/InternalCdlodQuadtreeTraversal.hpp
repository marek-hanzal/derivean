#pragma once

#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileQuadtreeHelpers.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

using SplitNodeSet = std::unordered_set<TerrainTileBoundsKey, TerrainTileBoundsKeyHash>;

[[nodiscard]] inline double sanitizeObserverAltitudeMeters(double altitudeMeters) noexcept {
    if (!std::isfinite(altitudeMeters) || altitudeMeters <= 0.0) {
        return 0.0;
    }
    return std::min(altitudeMeters, 0.5 * static_cast<double>(cdlodRootHalfExtentMeters));
}

[[nodiscard]] inline double computeNodeThreeDimensionalDistanceMeters(glm::dvec2 observerChartMeters,
                                                                      double observerAltitudeMeters,
                                                                      std::int32_t westMeters, std::int32_t northMeters,
                                                                      std::int32_t edgeMeters) noexcept {
    const double minimumEast = static_cast<double>(westMeters);
    const double maximumEast = minimumEast + static_cast<double>(edgeMeters);
    const double minimumSouth = static_cast<double>(northMeters);
    const double maximumSouth = minimumSouth + static_cast<double>(edgeMeters);
    const double deltaEast = std::max({minimumEast - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEast});
    const double deltaSouth =
        std::max({minimumSouth - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouth});
    return std::sqrt(deltaEast * deltaEast + deltaSouth * deltaSouth + observerAltitudeMeters * observerAltitudeMeters);
}

[[nodiscard]] inline bool shouldRefineNodeWithHysteresis(
    glm::dvec2 observerChartMeters, double observerAltitudeMeters, std::int32_t westMeters, std::int32_t northMeters,
    std::int32_t edgeMeters, const std::vector<TerrainTileBoundsKey>& sortedPreviousSplitKeys) noexcept {
    if (edgeMeters > cdlodMaximumTileEdgeMeters) {
        return true;
    }
    if (edgeMeters <= cdlodBaseTileEdgeMeters) {
        return false;
    }
    const double splitRadiusMeters = computeCdlodSplitRadiusMeters(edgeMeters / 2);
    const double distanceMeters = computeNodeThreeDimensionalDistanceMeters(observerChartMeters, observerAltitudeMeters,
                                                                            westMeters, northMeters, edgeMeters);
    if (distanceMeters < splitRadiusMeters) {
        return true;
    }
    const double mergeRadiusMeters = splitRadiusMeters * cdlodMergeHysteresisScale;
    if (distanceMeters >= mergeRadiusMeters) {
        return false;
    }
    const TerrainTileBoundsKey nodeKey{westMeters, northMeters, edgeMeters};
    return std::binary_search(sortedPreviousSplitKeys.begin(), sortedPreviousSplitKeys.end(), nodeKey);
}

inline void collectSplitNodes(SplitNodeSet& activeSplits, glm::dvec2 observerChartMeters, double observerAltitudeMeters,
                              std::int32_t westMeters, std::int32_t northMeters, std::int32_t edgeMeters,
                              const std::vector<TerrainTileBoundsKey>& sortedPreviousSplitKeys) {
    if (!shouldRefineNodeWithHysteresis(observerChartMeters, observerAltitudeMeters, westMeters, northMeters,
                                        edgeMeters, sortedPreviousSplitKeys)) {
        return;
    }
    activeSplits.insert(TerrainTileBoundsKey{westMeters, northMeters, edgeMeters});
    const std::int32_t halfEdge = edgeMeters / 2;
    collectSplitNodes(activeSplits, observerChartMeters, observerAltitudeMeters, westMeters, northMeters, halfEdge,
                      sortedPreviousSplitKeys);
    collectSplitNodes(activeSplits, observerChartMeters, observerAltitudeMeters, westMeters + halfEdge, northMeters,
                      halfEdge, sortedPreviousSplitKeys);
    collectSplitNodes(activeSplits, observerChartMeters, observerAltitudeMeters, westMeters, northMeters + halfEdge,
                      halfEdge, sortedPreviousSplitKeys);
    collectSplitNodes(activeSplits, observerChartMeters, observerAltitudeMeters, westMeters + halfEdge,
                      northMeters + halfEdge, halfEdge, sortedPreviousSplitKeys);
}

inline void enforceTwoToOneQuadtreeBalance(SplitNodeSet& activeSplits, std::int32_t rootMinimumEast,
                                           std::int32_t rootMaximumEast, std::int32_t rootMinimumSouth,
                                           std::int32_t rootMaximumSouth,
                                           std::vector<TerrainTileBoundsKey>& queueScratch) {
    queueScratch.assign(activeSplits.begin(), activeSplits.end());
    constexpr std::array<std::pair<std::int32_t, std::int32_t>, 4U> cardinalOffsets{{
        {-1, 0},
        {1, 0},
        {0, -1},
        {0, 1},
    }};
    while (!queueScratch.empty()) {
        const TerrainTileBoundsKey splitNode = queueScratch.back();
        queueScratch.pop_back();
        if (splitNode.edgeMeters >= cdlodRootHalfExtentMeters) {
            continue;
        }
        const std::int32_t parentEdge = splitNode.edgeMeters * 2;
        for (const auto [offsetEast, offsetSouth] : cardinalOffsets) {
            const std::int32_t neighborWest = splitNode.westMeters + offsetEast * splitNode.edgeMeters;
            const std::int32_t neighborNorth = splitNode.northMeters + offsetSouth * splitNode.edgeMeters;
            if (neighborWest < rootMinimumEast || neighborWest >= rootMaximumEast || neighborNorth < rootMinimumSouth ||
                neighborNorth >= rootMaximumSouth) {
                continue;
            }
            const TerrainTileBoundsKey neighborParent{
                .westMeters = snapCoordinateDown(neighborWest, parentEdge),
                .northMeters = snapCoordinateDown(neighborNorth, parentEdge),
                .edgeMeters = parentEdge,
            };
            if (activeSplits.insert(neighborParent).second) {
                queueScratch.push_back(neighborParent);
            }
        }
    }
}

inline void emitQuadtreeLeaves(const SplitNodeSet& activeSplits, std::int32_t westMeters, std::int32_t northMeters,
                               std::int32_t edgeMeters, std::vector<TerrainTileBoundsKey>& leavesOut) {
    const TerrainTileBoundsKey nodeKey{westMeters, northMeters, edgeMeters};
    if (!activeSplits.contains(nodeKey)) {
        leavesOut.push_back(nodeKey);
        return;
    }
    const std::int32_t halfEdge = edgeMeters / 2;
    emitQuadtreeLeaves(activeSplits, westMeters, northMeters, halfEdge, leavesOut);
    emitQuadtreeLeaves(activeSplits, westMeters + halfEdge, northMeters, halfEdge, leavesOut);
    emitQuadtreeLeaves(activeSplits, westMeters, northMeters + halfEdge, halfEdge, leavesOut);
    emitQuadtreeLeaves(activeSplits, westMeters + halfEdge, northMeters + halfEdge, halfEdge, leavesOut);
}

} // namespace derivean::render::terrainTileManager::detail
