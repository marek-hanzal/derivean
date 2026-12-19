#pragma once

#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct CompactEdgeEndpoints {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
};

// Compact 32-byte edge metrics for cache-friendly spreading and advection setup (5x smaller than VoronoiSphereEdge).
struct CompactEdgeMetrics {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double edgeLengthMeters = 0.0;
    double centerDistanceMeters = 0.0;
    double edgeLengthOverCenterDistance = 0.0;
};

// Cached static L2-friendly topology and geometry tables derived purely from immutable VoronoiSphereGrid geometry.
// Built strictly in grid.cellIncidentEdgeIndices slot order to guarantee exact 1T == NT bitwise parity.
struct CompactTectonicsGeometry {
    std::vector<std::uint32_t> cellIncidentNeighbors;                // size = cellCount * 6
    std::vector<std::uint8_t> cellIncidentReverseSlots;              // size = cellCount * 6
    std::vector<double> cellIncidentCenterDistancesMeters;           // size = cellCount * 6
    std::vector<core::Vector3Double> cellGradientHalfLengthTangents; // size = cellCount * 6 (0.5 * L_e * t_out)
    std::vector<CompactEdgeEndpoints> edgeEndpoints;                 // size = edgeCount (8 B/edge)
    std::vector<CompactEdgeMetrics> edgeMetrics;                     // size = edgeCount (32 B/edge)
};

// Thread-safe cache of immutable compact tectonics tables keyed on grid topology and planetary radius.
[[nodiscard]] inline std::shared_ptr<const CompactTectonicsGeometry> acquireCompactTectonicsGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    static std::mutex cacheMutex;
    static std::unordered_map<std::uint64_t, std::shared_ptr<const CompactTectonicsGeometry>> geometryCache;
    const std::uint64_t radiusBits = std::bit_cast<std::uint64_t>(grid.planetRadiusMeters);
    const std::uint64_t cacheKey = (static_cast<std::uint64_t>(grid.subdivisionLevel) << 48U) ^
                                   (static_cast<std::uint64_t>(grid.lloydRelaxationIterations) << 32U) ^
                                   static_cast<std::uint64_t>(grid.totalCellCount) ^
                                   (radiusBits * 0x9E3779B97F4A7C15ULL);
    {
        std::scoped_lock lock(cacheMutex);
        if (const auto found = geometryCache.find(cacheKey); found != geometryCache.end()) {
            return found->second;
        }
    }

    auto geometry = std::make_shared<CompactTectonicsGeometry>();
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t slotCount = static_cast<std::size_t>(cellCount) * 6U;

    geometry->cellIncidentNeighbors.assign(slotCount, 0U);
    geometry->cellIncidentReverseSlots.assign(slotCount, 0U);
    geometry->cellIncidentCenterDistancesMeters.assign(slotCount, 1.0);
    geometry->cellGradientHalfLengthTangents.assign(slotCount, core::Vector3Double{});
    geometry->edgeEndpoints.resize(edgeCount);
    geometry->edgeMetrics.resize(edgeCount);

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

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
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

    std::scoped_lock lock(cacheMutex);
    if (geometryCache.size() >= 16U) {
        geometryCache.clear();
    }
    auto [iterator, inserted] = geometryCache.emplace(cacheKey, std::move(geometry));
    return iterator->second;
}

} // namespace derivean::simulation::columnTectonics
