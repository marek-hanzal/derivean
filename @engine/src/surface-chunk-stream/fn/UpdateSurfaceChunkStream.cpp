#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {
namespace {

// Preserves strict 2:1 quadtree balance across all altitudes because altitudeFloorMeters and
// maximumSurfaceChunkEdgeMeters are constant for a given tree evaluation and surfaceRefinementRangeInChunks >= 2.
// Capping outer chunks at 262,144 m (16.4 km/cell) keeps high-altitude curved horizons smooth without coarse facets.
inline constexpr int maximumSurfaceChunkEdgeMeters = static_cast<int>(1U << 18U);

[[nodiscard]] bool shouldRefine(glm::ivec2 center, int altitudeFloorMeters, int west, int north, int edge) noexcept {
    if (edge > maximumSurfaceChunkEdgeMeters) {
        return true;
    }
    const int eastDistance = std::max({west - center.x, center.x - west - edge, 0});
    const int southDistance = std::max({north - center.y, center.y - north - edge, 0});
    const int effectiveDistance = std::max({eastDistance, southDistance, altitudeFloorMeters});
    return edge > smallestSurfaceChunkMeters &&
           effectiveDistance < surfaceDetailClearanceMeters + surfaceRefinementRangeInChunks * edge;
}

void selectSurfaceChunks(std::vector<SurfaceChunk>& result, glm::ivec2 center, int altitudeFloorMeters, int west,
                         int north, int edge) {
    if (!shouldRefine(center, altitudeFloorMeters, west, north, edge)) {
        result.push_back({west, north, edge});
        return;
    }
    const int half = edge / 2;
    selectSurfaceChunks(result, center, altitudeFloorMeters, west, north, half);
    selectSurfaceChunks(result, center, altitudeFloorMeters, west + half, north, half);
    selectSurfaceChunks(result, center, altitudeFloorMeters, west, north + half, half);
    selectSurfaceChunks(result, center, altitudeFloorMeters, west + half, north + half, half);
}

[[nodiscard]] int snapDown(int coordinate, int edge) noexcept {
    const int remainder = coordinate % edge;
    return coordinate - remainder - (remainder < 0 ? edge : 0);
}

[[nodiscard]] int quantizeAltitudeFloorMeters(double altitudeMeters) noexcept {
    if (!std::isfinite(altitudeMeters) || altitudeMeters <= static_cast<double>(surfaceDetailClearanceMeters)) {
        return 0;
    }
    // Keep finest voxels right beneath low-altitude flight and scale smoothly with high altitude.
    const double scaled = 0.35 * (altitudeMeters - static_cast<double>(surfaceDetailClearanceMeters));
    const double clamped = std::min(scaled, 0.5 * static_cast<double>(outerSurfaceChartExtentMeters));
    return static_cast<int>(std::floor(clamped / surfaceStreamAnchorStepMeters)) * surfaceStreamAnchorStepMeters;
}

} // namespace

void updateSurfaceChunkStream(SurfaceChunkStream& stream, glm::dvec2 chartPositionMeters, double altitudeMeters) {
    const glm::ivec2 center{
        static_cast<int>(std::round(chartPositionMeters.x / surfaceStreamAnchorStepMeters)) *
            surfaceStreamAnchorStepMeters,
        static_cast<int>(std::round(chartPositionMeters.y / surfaceStreamAnchorStepMeters)) *
            surfaceStreamAnchorStepMeters,
    };
    const int altitudeFloor = quantizeAltitudeFloorMeters(altitudeMeters);
    if (!stream.chunks.empty() && stream.centerMeters == center && stream.altitudeFloorMeters == altitudeFloor) {
        return;
    }
    stream.centerMeters = center;
    stream.altitudeFloorMeters = altitudeFloor;
    stream.chunks.clear();
    constexpr int extent = outerSurfaceChartExtentMeters;
    selectSurfaceChunks(stream.chunks, center, altitudeFloor, -extent, -extent, extent);
    selectSurfaceChunks(stream.chunks, center, altitudeFloor, 0, -extent, extent);
    selectSurfaceChunks(stream.chunks, center, altitudeFloor, -extent, 0, extent);
    selectSurfaceChunks(stream.chunks, center, altitudeFloor, 0, 0, extent);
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
            return !shouldRefine(center, altitudeFloor, snapDown(east, coarseEdge), snapDown(south, coarseEdge),
                                 coarseEdge) &&
                   (coarseEdge == extent || shouldRefine(center, altitudeFloor, snapDown(east, parentEdge),
                                                         snapDown(south, parentEdge), parentEdge));
        };
        const auto hasFinerNeighbor = [&](int east, int south) {
            return east >= -extent && east < extent && south >= -extent && south < extent &&
                   shouldRefine(center, altitudeFloor, snapDown(east, edge), snapDown(south, edge), edge);
        };
        chunk.coarseEdges =
            static_cast<std::uint8_t>((hasCoarserNeighbor(west - 1, north + edge / 2) ? westCoarseEdge : 0U) |
                                      (hasCoarserNeighbor(west + edge, north + edge / 2) ? eastCoarseEdge : 0U) |
                                      (hasCoarserNeighbor(west + edge / 2, north - 1) ? northCoarseEdge : 0U) |
                                      (hasCoarserNeighbor(west + edge / 2, north + edge) ? southCoarseEdge : 0U));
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
