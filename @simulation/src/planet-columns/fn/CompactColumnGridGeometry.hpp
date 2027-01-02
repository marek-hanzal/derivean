#pragma once

#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "scratch-memory/fn/SoftwarePrefetch.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::planetColumns {

struct CompactEdgeEndpoints {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
};

// Compact 32-byte edge metrics for cache-friendly spreading, aeolian, and advection setup (5x smaller than
// VoronoiSphereEdge).
struct CompactEdgeMetrics {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double edgeLengthMeters = 0.0;
    double centerDistanceMeters = 0.0;
    double edgeLengthOverCenterDistance = 0.0;
};

// Cached static L2-friendly topology and geometry tables derived purely from immutable VoronoiSphereGrid geometry.
// Built strictly in grid.cellIncidentEdgeIndices slot order to guarantee exact 1T == NT bitwise parity.
struct CompactColumnGridGeometry {
    std::vector<std::uint32_t> cellIncidentNeighbors;                // size = cellCount * 6
    std::vector<std::uint8_t> cellIncidentReverseSlots;              // size = cellCount * 6
    std::vector<double> cellIncidentCenterDistancesMeters;           // size = cellCount * 6
    std::vector<core::Vector3Double> cellGradientHalfLengthTangents; // size = cellCount * 6 (0.5 * L_e * t_out)
    std::vector<CompactEdgeEndpoints> edgeEndpoints;                 // size = edgeCount (8 B/edge)
    std::vector<CompactEdgeMetrics> edgeMetrics;                     // size = edgeCount (32 B/edge)
    // Dual Voronoi-vertex (Delaunay triangle) <-> edge incidence for exact crack-tip (deg=1) vs fault-wall (deg=2)
    // vs triple-junction (deg=3) fracture topology.
    std::vector<std::array<std::uint32_t, 3U>> triangleIncidentEdgeIndices; // size = triangleCount
    std::vector<std::array<std::uint32_t, 2U>> edgeEndpointTriangleIndices; // size = edgeCount
};

// Thread-safe cache of immutable compact column-grid topology tables keyed on grid topology and planetary radius.
[[nodiscard]] inline std::shared_ptr<const CompactColumnGridGeometry> acquireCompactColumnGridGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return acquireCachedVoronoiGridGeometry<CompactColumnGridGeometry>(grid, [&]() {
        auto geometry = std::make_shared<CompactColumnGridGeometry>();
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t edgeCount = grid.edges.size();
        const std::size_t slotCount = static_cast<std::size_t>(cellCount) * 6U;

        geometry->cellIncidentNeighbors.assign(slotCount, 0U);
        geometry->cellIncidentReverseSlots.assign(slotCount, 0U);
        geometry->cellIncidentCenterDistancesMeters.assign(slotCount, 1.0);
        geometry->cellGradientHalfLengthTangents.assign(slotCount, core::Vector3Double{});
        geometry->edgeEndpoints.resize(edgeCount);
        geometry->edgeMetrics.resize(edgeCount);
        const std::size_t triangleCount = grid.triangles.size();
        geometry->triangleIncidentEdgeIndices.assign(triangleCount, {0U, 0U, 0U});
        geometry->edgeEndpointTriangleIndices.assign(edgeCount, {0U, 0U});
        std::vector<std::uint8_t> edgeTriangleCount(edgeCount, 0U);

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double clampedDistance = std::max(edge.centerDistanceMeters, 1.0);
            geometry->edgeEndpoints[edgeIndex] = CompactEdgeEndpoints{
                .firstCellIndex = edge.firstCellIndex,
                .secondCellIndex = edge.secondCellIndex,
            };
            geometry->edgeMetrics[edgeIndex] = CompactEdgeMetrics{
                .firstCellIndex = edge.firstCellIndex,
                .secondCellIndex = edge.secondCellIndex,
                .edgeLengthMeters = edge.edgeLengthMeters,
                .centerDistanceMeters = clampedDistance,
                .edgeLengthOverCenterDistance = edge.edgeLengthMeters / clampedDistance,
            };
        }

        const auto* edgesData = grid.edges.data();
        constexpr std::size_t edgeGatherPrefetchLookahead = 6U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            scratchMemory::prefetchIndexedRowLookaheadLowLocality(grid.cellIncidentEdgeIndices,
                                                                  grid.cellPolygonVertexCounts, cellIndex, cellCount,
                                                                  edgeGatherPrefetchLookahead, edgesData);
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                if (slot >= neighborCount) {
                    geometry->cellIncidentNeighbors[baseSlot + slot] = cellIndex;
                    geometry->cellIncidentReverseSlots[baseSlot + slot] = 0U;
                    geometry->cellIncidentCenterDistancesMeters[baseSlot + slot] = 1.0;
                    geometry->cellGradientHalfLengthTangents[baseSlot + slot] = core::Vector3Double{};
                    continue;
                }
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const bool isFirst = (edge.firstCellIndex == cellIndex);
                const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& outwardTangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double halfEdgeLength = 0.5 * edge.edgeLengthMeters;

                geometry->cellIncidentNeighbors[baseSlot + slot] = neighborIndex;
                geometry->cellIncidentCenterDistancesMeters[baseSlot + slot] = std::max(edge.centerDistanceMeters, 1.0);
                geometry->cellGradientHalfLengthTangents[baseSlot + slot] = core::Vector3Double{
                    outwardTangent.coordinateX * halfEdgeLength,
                    outwardTangent.coordinateY * halfEdgeLength,
                    outwardTangent.coordinateZ * halfEdgeLength,
                };

                std::uint8_t reverseSlot = 0U;
                const std::uint8_t neighborDegree = grid.cellPolygonVertexCounts[neighborIndex];
                for (std::uint8_t candidateSlot = 0U; candidateSlot < neighborDegree; ++candidateSlot) {
                    if (grid.cellIncidentEdgeIndices[neighborIndex][candidateSlot] == edgeIndex) {
                        reverseSlot = candidateSlot;
                        break;
                    }
                }
                geometry->cellIncidentReverseSlots[baseSlot + slot] = reverseSlot;
            }
        }

        for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
            const auto& triangle = grid.triangles[triangleIndex];
            for (std::uint8_t localEdge = 0U; localEdge < 3U; ++localEdge) {
                const std::uint32_t firstVertexCellIndex = triangle.vertexIndices[localEdge];
                const std::uint32_t secondVertexCellIndex = triangle.vertexIndices[(localEdge + 1U) % 3U];
                std::uint32_t matchedEdge = 0U;
                const std::uint8_t firstVertexNeighborCount = grid.cellPolygonVertexCounts[firstVertexCellIndex];
                for (std::uint8_t slot = 0U; slot < firstVertexNeighborCount; ++slot) {
                    const std::uint32_t candidateEdge = grid.cellIncidentEdgeIndices[firstVertexCellIndex][slot];
                    const auto& edge = grid.edges[candidateEdge];
                    const std::uint32_t otherCell =
                        (edge.firstCellIndex == firstVertexCellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                    if (otherCell == secondVertexCellIndex) {
                        matchedEdge = candidateEdge;
                        break;
                    }
                }
                geometry->triangleIncidentEdgeIndices[triangleIndex][localEdge] = matchedEdge;
                const std::uint8_t writeSlot = edgeTriangleCount[matchedEdge];
                if (writeSlot < 2U) {
                    geometry->edgeEndpointTriangleIndices[matchedEdge][writeSlot] =
                        static_cast<std::uint32_t>(triangleIndex);
                    edgeTriangleCount[matchedEdge] = static_cast<std::uint8_t>(writeSlot + 1U);
                }
            }
        }

        return geometry;
    });
}

} // namespace derivean::simulation::planetColumns
