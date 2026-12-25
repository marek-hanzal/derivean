#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkQuadtreeNodeKey.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceExplorer::detail {

struct SurfaceChunkQuadtreeNodeKeyHash {
    [[nodiscard]] std::size_t operator()(const SurfaceChunkQuadtreeNodeKey& key) const noexcept {
        std::uint64_t hashValue = static_cast<std::uint32_t>(key.westMeters);
        hashValue = (hashValue * 0x9e3779b97f4a7c15ULL) ^ static_cast<std::uint32_t>(key.northMeters);
        hashValue = (hashValue * 0xbf58476d1ce4e5b9ULL) ^ static_cast<std::uint32_t>(key.edgeMeters);
        return static_cast<std::size_t>(hashValue ^ (hashValue >> 31U));
    }
};

using SplitNodeSet = std::unordered_set<SurfaceChunkQuadtreeNodeKey, SurfaceChunkQuadtreeNodeKeyHash>;

[[nodiscard]] inline int snapQuadtreeCoordinateDown(int coordinateMeters, int edgeMeters) noexcept {
    const int remainderMeters = coordinateMeters % edgeMeters;
    return coordinateMeters - remainderMeters - (remainderMeters < 0 ? edgeMeters : 0);
}

// Guarantees strict 2:1 balance between all cardinal neighbors even across arbitrary hysteresis states.
inline void enforceTwoToOneQuadtreeBalance(SplitNodeSet& activeSplitNodes) {
    constexpr int extentMeters = outerSurfaceChartExtentMeters;
    std::vector<SurfaceChunkQuadtreeNodeKey> pendingNodes(activeSplitNodes.begin(), activeSplitNodes.end());
    for (std::size_t queueIndex = 0U; queueIndex < pendingNodes.size(); ++queueIndex) {
        const SurfaceChunkQuadtreeNodeKey node = pendingNodes[queueIndex];
        const int neighborEdgeMeters = node.edgeMeters * 2;
        if (neighborEdgeMeters > extentMeters) {
            continue;
        }
        const int centerEastMeters = node.westMeters + node.edgeMeters / 2;
        const int centerNorthMeters = node.northMeters + node.edgeMeters / 2;
        const std::array<std::pair<int, int>, 4U> cardinalProbes{{
            {node.westMeters - 1, centerNorthMeters},
            {node.westMeters + node.edgeMeters, centerNorthMeters},
            {centerEastMeters, node.northMeters - 1},
            {centerEastMeters, node.northMeters + node.edgeMeters},
        }};
        for (const auto& [probeEastMeters, probeNorthMeters] : cardinalProbes) {
            if (probeEastMeters < -extentMeters || probeEastMeters >= extentMeters ||
                probeNorthMeters < -extentMeters || probeNorthMeters >= extentMeters) {
                continue;
            }
            for (int requiredEdgeMeters = neighborEdgeMeters; requiredEdgeMeters <= extentMeters;
                 requiredEdgeMeters *= 2) {
                const SurfaceChunkQuadtreeNodeKey neighborKey{
                    snapQuadtreeCoordinateDown(probeEastMeters, requiredEdgeMeters),
                    snapQuadtreeCoordinateDown(probeNorthMeters, requiredEdgeMeters),
                    requiredEdgeMeters,
                };
                if (!activeSplitNodes.insert(neighborKey).second) {
                    break;
                }
                pendingNodes.push_back(neighborKey);
            }
        }
    }
}

inline void computeBalancedLeafEdgeFlags(const SplitNodeSet& activeSplitNodes, std::vector<SurfaceChunk>& chunksInOut) {
    constexpr int extentMeters = outerSurfaceChartExtentMeters;
    const auto isNodeSplit = [&](int westMeters, int northMeters, int edgeMeters) noexcept {
        return activeSplitNodes.contains(SurfaceChunkQuadtreeNodeKey{westMeters, northMeters, edgeMeters});
    };
    for (SurfaceChunk& chunk : chunksInOut) {
        const int westMeters = chunk.westMeters;
        const int northMeters = chunk.northMeters;
        const int edgeMeters = chunk.edgeMeters;
        const int coarseEdgeMeters = edgeMeters * 2;
        const auto hasCoarserNeighbor = [&](int probeEastMeters, int probeNorthMeters) noexcept {
            if (coarseEdgeMeters > extentMeters || probeEastMeters < -extentMeters || probeEastMeters >= extentMeters ||
                probeNorthMeters < -extentMeters || probeNorthMeters >= extentMeters) {
                return false;
            }
            const int coarseWestMeters = snapQuadtreeCoordinateDown(probeEastMeters, coarseEdgeMeters);
            const int coarseNorthMeters = snapQuadtreeCoordinateDown(probeNorthMeters, coarseEdgeMeters);
            if (isNodeSplit(coarseWestMeters, coarseNorthMeters, coarseEdgeMeters)) {
                return false;
            }
            if (coarseEdgeMeters == extentMeters) {
                return true;
            }
            const int parentEdgeMeters = coarseEdgeMeters * 2;
            return isNodeSplit(snapQuadtreeCoordinateDown(probeEastMeters, parentEdgeMeters),
                               snapQuadtreeCoordinateDown(probeNorthMeters, parentEdgeMeters), parentEdgeMeters);
        };
        const auto hasFinerNeighbor = [&](int probeEastMeters, int probeNorthMeters) noexcept {
            return probeEastMeters >= -extentMeters && probeEastMeters < extentMeters &&
                   probeNorthMeters >= -extentMeters && probeNorthMeters < extentMeters &&
                   isNodeSplit(snapQuadtreeCoordinateDown(probeEastMeters, edgeMeters),
                               snapQuadtreeCoordinateDown(probeNorthMeters, edgeMeters), edgeMeters);
        };
        const int halfEdgeMeters = edgeMeters / 2;
        chunk.coarseEdges = static_cast<std::uint8_t>(
            (hasCoarserNeighbor(westMeters - 1, northMeters + halfEdgeMeters) ? westCoarseEdge : 0U) |
            (hasCoarserNeighbor(westMeters + edgeMeters, northMeters + halfEdgeMeters) ? eastCoarseEdge : 0U) |
            (hasCoarserNeighbor(westMeters + halfEdgeMeters, northMeters - 1) ? northCoarseEdge : 0U) |
            (hasCoarserNeighbor(westMeters + halfEdgeMeters, northMeters + edgeMeters) ? southCoarseEdge : 0U));
        const auto finerEdges = static_cast<std::uint8_t>(
            (hasFinerNeighbor(westMeters - 1, northMeters + halfEdgeMeters) ? westCoarseEdge : 0U) |
            (hasFinerNeighbor(westMeters + edgeMeters, northMeters + halfEdgeMeters) ? eastCoarseEdge : 0U) |
            (hasFinerNeighbor(westMeters + halfEdgeMeters, northMeters - 1) ? northCoarseEdge : 0U) |
            (hasFinerNeighbor(westMeters + halfEdgeMeters, northMeters + edgeMeters) ? southCoarseEdge : 0U));
        chunk.fineEdges =
            static_cast<std::uint8_t>(static_cast<unsigned>(finerEdges) & ~static_cast<unsigned>(chunk.coarseEdges));
    }
}

} // namespace derivean::engine::surfaceExplorer::detail
