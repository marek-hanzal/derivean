#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

namespace {

[[nodiscard]] bool shouldRefine(glm::ivec2 center, int west, int north, int edge) noexcept {
    const int eastDistance = std::max({west - center.x, center.x - west - edge, 0});
    const int southDistance = std::max({north - center.y, center.y - north - edge, 0});
    return edge > smallestSurfaceChunkMeters &&
           std::max(eastDistance, southDistance) < surfaceDetailClearanceMeters + surfaceRefinementRangeInChunks * edge;
}

void selectSurfaceChunks(std::vector<SurfaceChunk>& result, glm::ivec2 center, int west, int north, int edge) {
    if (!shouldRefine(center, west, north, edge)) {
        result.push_back({west, north, edge});
        return;
    }
    const int half = edge / 2;
    selectSurfaceChunks(result, center, west, north, half);
    selectSurfaceChunks(result, center, west + half, north, half);
    selectSurfaceChunks(result, center, west, north + half, half);
    selectSurfaceChunks(result, center, west + half, north + half, half);
}

[[nodiscard]] int snapDown(int coordinate, int edge) noexcept {
    const int remainder = coordinate % edge;
    return coordinate - remainder - (remainder < 0 ? edge : 0);
}

} // namespace

void updateSurfaceChunkStream(SurfaceChunkStream& stream, glm::dvec2 chartPositionMeters) {
    const glm::ivec2 center{
        static_cast<int>(std::round(chartPositionMeters.x / surfaceStreamAnchorStepMeters)) *
            surfaceStreamAnchorStepMeters,
        static_cast<int>(std::round(chartPositionMeters.y / surfaceStreamAnchorStepMeters)) *
            surfaceStreamAnchorStepMeters,
    };
    if (!stream.chunks.empty() && stream.centerMeters == center) {
        return;
    }
    stream.centerMeters = center;
    stream.chunks.clear();
    constexpr int extent = outerSurfaceChartExtentMeters;
    selectSurfaceChunks(stream.chunks, center, -extent, -extent, extent);
    selectSurfaceChunks(stream.chunks, center, 0, -extent, extent);
    selectSurfaceChunks(stream.chunks, center, -extent, 0, extent);
    selectSurfaceChunks(stream.chunks, center, 0, 0, extent);
    for (auto& chunk : stream.chunks) {
        const int west = chunk.westMeters;
        const int north = chunk.northMeters;
        const int edge = chunk.edgeMeters;
        const int coarseEdge = edge * 2;
        const auto hasCoarserNeighbor = [&](int east, int south) {
            if (coarseEdge > extent || east < -extent || east >= extent || south < -extent || south >= extent) {
                return false;
            }
            const int parentEdge = coarseEdge * 2;
            // Refinement is monotone across ancestors. A tile is selected when it is a leaf
            // under the same split rule and its parent is refined (or the tile is a root).
            return !shouldRefine(center, snapDown(east, coarseEdge), snapDown(south, coarseEdge), coarseEdge) &&
                   (coarseEdge == extent ||
                    shouldRefine(center, snapDown(east, parentEdge), snapDown(south, parentEdge), parentEdge));
        };
        const auto hasFinerNeighbor = [&](int east, int south) {
            return east >= -extent && east < extent && south >= -extent && south < extent &&
                   shouldRefine(center, snapDown(east, edge), snapDown(south, edge), edge);
        };
        chunk.coarseEdges =
            static_cast<std::uint8_t>((hasCoarserNeighbor(west - 1, north + edge / 2) ? westCoarseEdge : 0U) |
                                      (hasCoarserNeighbor(west + edge, north + edge / 2) ? eastCoarseEdge : 0U) |
                                      (hasCoarserNeighbor(west + edge / 2, north - 1) ? northCoarseEdge : 0U) |
                                      (hasCoarserNeighbor(west + edge / 2, north + edge) ? southCoarseEdge : 0U));
        // A coarser leaf can contain this hypothetical same-size tile.
        const auto finer =
            static_cast<std::uint8_t>((hasFinerNeighbor(west - 1, north + edge / 2) ? westCoarseEdge : 0U) |
                                      (hasFinerNeighbor(west + edge, north + edge / 2) ? eastCoarseEdge : 0U) |
                                      (hasFinerNeighbor(west + edge / 2, north - 1) ? northCoarseEdge : 0U) |
                                      (hasFinerNeighbor(west + edge / 2, north + edge) ? southCoarseEdge : 0U));
        chunk.fineEdges =
            static_cast<std::uint8_t>(static_cast<unsigned>(finer) & ~static_cast<unsigned>(chunk.coarseEdges));
    }
}

} // namespace derivean::engine::surfaceExplorer
