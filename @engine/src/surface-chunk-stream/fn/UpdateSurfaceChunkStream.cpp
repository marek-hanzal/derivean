#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/BalanceSurfaceChunkQuadtree.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double chartTeleportResetThresholdMeters = 1024.0;

[[nodiscard]] double sanitizeObserverAltitudeMeters(double altitudeMeters) noexcept {
    if (!std::isfinite(altitudeMeters) || altitudeMeters <= 0.0) {
        return 0.0;
    }
    return std::min(altitudeMeters, 0.5 * static_cast<double>(outerSurfaceChartExtentMeters));
}

[[nodiscard]] double computeNodeHorizontalChebyshevDistanceMeters(glm::dvec2 observerChartMeters, int westMeters,
                                                                  int northMeters, int edgeMeters) noexcept {
    const double minimumEastMeters = static_cast<double>(westMeters);
    const double maximumEastMeters = static_cast<double>(westMeters + edgeMeters);
    const double minimumNorthMeters = static_cast<double>(northMeters);
    const double maximumNorthMeters = static_cast<double>(northMeters + edgeMeters);
    const double deltaEastMeters =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaNorthMeters =
        std::max({minimumNorthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumNorthMeters});
    return std::max(deltaEastMeters, deltaNorthMeters);
}

[[nodiscard]] double computeNodeThreeDimensionalDistanceMeters(glm::dvec2 observerChartMeters,
                                                               double observerAltitudeMeters, int westMeters,
                                                               int northMeters, int edgeMeters) noexcept {
    const double minimumEastMeters = static_cast<double>(westMeters);
    const double maximumEastMeters = static_cast<double>(westMeters + edgeMeters);
    const double minimumNorthMeters = static_cast<double>(northMeters);
    const double maximumNorthMeters = static_cast<double>(northMeters + edgeMeters);
    const double deltaEastMeters =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaNorthMeters =
        std::max({minimumNorthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumNorthMeters});
    return std::sqrt(deltaEastMeters * deltaEastMeters + deltaNorthMeters * deltaNorthMeters +
                     observerAltitudeMeters * observerAltitudeMeters);
}

[[nodiscard]] bool shouldRefineNodeWithHysteresis(
    glm::dvec2 observerChartMeters, double observerAltitudeMeters, int westMeters, int northMeters, int edgeMeters,
    const std::vector<SurfaceChunkQuadtreeNodeKey>& sortedPreviousSplitKeys) noexcept {
    if (edgeMeters > maximumSurfaceChunkEdgeMeters) {
        return true;
    }
    if (edgeMeters <= smallestSurfaceChunkMeters) {
        return false;
    }
    if (edgeMeters >= surfaceBandCPerimeterAlignmentEdgeMeters) {
        const double horizontalChebyshevMeters =
            computeNodeHorizontalChebyshevDistanceMeters(observerChartMeters, westMeters, northMeters, edgeMeters);
        if (horizontalChebyshevMeters < surfaceBandCPerimeterAlignmentHalfExtentMeters) {
            return true;
        }
        const double mergeHalfExtentMeters =
            surfaceBandCPerimeterAlignmentHalfExtentMeters * surfaceChunkMergeHysteresisScale;
        if (horizontalChebyshevMeters >= mergeHalfExtentMeters) {
            return false;
        }
        const SurfaceChunkQuadtreeNodeKey nodeKey{westMeters, northMeters, edgeMeters};
        return std::binary_search(sortedPreviousSplitKeys.begin(), sortedPreviousSplitKeys.end(), nodeKey);
    }
    const double splitRadiusMeters = computeSurfaceChunkSplitRadiusMeters(edgeMeters);
    const double distanceMeters = computeNodeThreeDimensionalDistanceMeters(observerChartMeters, observerAltitudeMeters,
                                                                            westMeters, northMeters, edgeMeters);
    if (distanceMeters < splitRadiusMeters) {
        return true;
    }
    const double mergeRadiusMeters = splitRadiusMeters * surfaceChunkMergeHysteresisScale;
    if (distanceMeters >= mergeRadiusMeters) {
        return false;
    }
    const SurfaceChunkQuadtreeNodeKey nodeKey{westMeters, northMeters, edgeMeters};
    return std::binary_search(sortedPreviousSplitKeys.begin(), sortedPreviousSplitKeys.end(), nodeKey);
}

void collectSplitQuadtreeNodes(detail::SplitNodeSet& activeSplitNodes, glm::dvec2 observerChartMeters,
                               double observerAltitudeMeters, int westMeters, int northMeters, int edgeMeters,
                               const std::vector<SurfaceChunkQuadtreeNodeKey>& sortedPreviousSplitKeys) {
    if (!shouldRefineNodeWithHysteresis(observerChartMeters, observerAltitudeMeters, westMeters, northMeters,
                                        edgeMeters, sortedPreviousSplitKeys)) {
        return;
    }
    activeSplitNodes.insert(SurfaceChunkQuadtreeNodeKey{westMeters, northMeters, edgeMeters});
    const int halfEdgeMeters = edgeMeters / 2;
    collectSplitQuadtreeNodes(activeSplitNodes, observerChartMeters, observerAltitudeMeters, westMeters, northMeters,
                              halfEdgeMeters, sortedPreviousSplitKeys);
    collectSplitQuadtreeNodes(activeSplitNodes, observerChartMeters, observerAltitudeMeters,
                              westMeters + halfEdgeMeters, northMeters, halfEdgeMeters, sortedPreviousSplitKeys);
    collectSplitQuadtreeNodes(activeSplitNodes, observerChartMeters, observerAltitudeMeters, westMeters,
                              northMeters + halfEdgeMeters, halfEdgeMeters, sortedPreviousSplitKeys);
    collectSplitQuadtreeNodes(activeSplitNodes, observerChartMeters, observerAltitudeMeters,
                              westMeters + halfEdgeMeters, northMeters + halfEdgeMeters, halfEdgeMeters,
                              sortedPreviousSplitKeys);
}

void emitQuadtreeLeaves(const detail::SplitNodeSet& activeSplitNodes, std::vector<SurfaceChunk>& chunksOut,
                        int westMeters, int northMeters, int edgeMeters) {
    const SurfaceChunkQuadtreeNodeKey nodeKey{westMeters, northMeters, edgeMeters};
    if (!activeSplitNodes.contains(nodeKey)) {
        chunksOut.push_back({westMeters, northMeters, edgeMeters});
        return;
    }
    const int halfEdgeMeters = edgeMeters / 2;
    emitQuadtreeLeaves(activeSplitNodes, chunksOut, westMeters, northMeters, halfEdgeMeters);
    emitQuadtreeLeaves(activeSplitNodes, chunksOut, westMeters + halfEdgeMeters, northMeters, halfEdgeMeters);
    emitQuadtreeLeaves(activeSplitNodes, chunksOut, westMeters, northMeters + halfEdgeMeters, halfEdgeMeters);
    emitQuadtreeLeaves(activeSplitNodes, chunksOut, westMeters + halfEdgeMeters, northMeters + halfEdgeMeters,
                       halfEdgeMeters);
}

} // namespace

void updateSurfaceChunkStream(SurfaceChunkStream& stream, glm::dvec2 chartPositionMeters, double altitudeMeters) {
    const double sanitizedAltitudeMeters = sanitizeObserverAltitudeMeters(altitudeMeters);
    if (stream.chunks.empty()) {
        stream.previousSplitNodeKeys.clear();
        stream.hasInitializedQuadtree = false;
    } else if (stream.hasInitializedQuadtree) {
        const double deltaEastMeters = chartPositionMeters.x - stream.lastObserverChartMeters.x;
        const double deltaNorthMeters = chartPositionMeters.y - stream.lastObserverChartMeters.y;
        const double chartShiftSquaredMeters = deltaEastMeters * deltaEastMeters + deltaNorthMeters * deltaNorthMeters;
        if (chartShiftSquaredMeters == 0.0 && sanitizedAltitudeMeters == stream.lastObserverAltitudeMeters) {
            return;
        }
        if (chartShiftSquaredMeters > chartTeleportResetThresholdMeters * chartTeleportResetThresholdMeters) {
            stream.previousSplitNodeKeys.clear();
        }
    }

    detail::SplitNodeSet activeSplitNodes;
    activeSplitNodes.reserve(std::max<std::size_t>(stream.previousSplitNodeKeys.size() + 64U, 1024U));
    constexpr int extentMeters = outerSurfaceChartExtentMeters;
    collectSplitQuadtreeNodes(activeSplitNodes, chartPositionMeters, sanitizedAltitudeMeters, -extentMeters,
                              -extentMeters, extentMeters, stream.previousSplitNodeKeys);
    collectSplitQuadtreeNodes(activeSplitNodes, chartPositionMeters, sanitizedAltitudeMeters, 0, -extentMeters,
                              extentMeters, stream.previousSplitNodeKeys);
    collectSplitQuadtreeNodes(activeSplitNodes, chartPositionMeters, sanitizedAltitudeMeters, -extentMeters, 0,
                              extentMeters, stream.previousSplitNodeKeys);
    collectSplitQuadtreeNodes(activeSplitNodes, chartPositionMeters, sanitizedAltitudeMeters, 0, 0, extentMeters,
                              stream.previousSplitNodeKeys);
    detail::enforceTwoToOneQuadtreeBalance(activeSplitNodes);

    std::vector<SurfaceChunkQuadtreeNodeKey> sortedNextSplitKeys(activeSplitNodes.begin(), activeSplitNodes.end());
    std::ranges::sort(sortedNextSplitKeys);

    stream.lastObserverChartMeters = chartPositionMeters;
    stream.lastObserverAltitudeMeters = sanitizedAltitudeMeters;
    stream.centerMeters = glm::ivec2{
        static_cast<int>(std::lround(chartPositionMeters.x)),
        static_cast<int>(std::lround(chartPositionMeters.y)),
    };
    stream.altitudeFloorMeters = static_cast<int>(std::lround(sanitizedAltitudeMeters));

    if (stream.hasInitializedQuadtree && !stream.chunks.empty() &&
        sortedNextSplitKeys == stream.previousSplitNodeKeys) {
        return;
    }

    stream.previousSplitNodeKeys = std::move(sortedNextSplitKeys);
    stream.hasInitializedQuadtree = true;
    stream.chunks.clear();
    emitQuadtreeLeaves(activeSplitNodes, stream.chunks, -extentMeters, -extentMeters, extentMeters);
    emitQuadtreeLeaves(activeSplitNodes, stream.chunks, 0, -extentMeters, extentMeters);
    emitQuadtreeLeaves(activeSplitNodes, stream.chunks, -extentMeters, 0, extentMeters);
    emitQuadtreeLeaves(activeSplitNodes, stream.chunks, 0, 0, extentMeters);
    detail::computeBalancedLeafEdgeFlags(activeSplitNodes, stream.chunks);
}

} // namespace derivean::engine::surfaceExplorer
