#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/SmoothInterpolation.hpp"
#include "tectonic-relief/schema/PlanetaryTectonicRelief.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::engine::tectonicRelief {

inline constexpr std::uint32_t invalidTopologyIndex = std::numeric_limits<std::uint32_t>::max();

[[nodiscard]] inline std::uint32_t findVoronoiEdgeIndex(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                        std::uint32_t firstCell, std::uint32_t secondCell) noexcept {
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[firstCell];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[firstCell][slot];
        const auto& edge = grid.edges[edgeIndex];
        if ((edge.firstCellIndex == firstCell && edge.secondCellIndex == secondCell) ||
            (edge.firstCellIndex == secondCell && edge.secondCellIndex == firstCell)) {
            return edgeIndex;
        }
    }
    return invalidTopologyIndex;
}

[[nodiscard]] inline double computeSphericalDistanceToGreatCircleMeters(const glm::dvec3& pointUnit,
                                                                        const glm::dvec3& firstEndpointUnit,
                                                                        const glm::dvec3& secondEndpointUnit,
                                                                        double planetRadiusMeters) noexcept {
    const glm::dvec3 planeNormal = glm::cross(firstEndpointUnit, secondEndpointUnit);
    const double normalLength = glm::length(planeNormal);
    if (!(normalLength > 1.0e-12)) {
        return 0.0;
    }
    const double sineDistance = std::min(1.0, std::abs(glm::dot(pointUnit, planeNormal / normalLength)));
    return planetRadiusMeters * std::asin(sineDistance);
}

[[nodiscard]] inline double computeSafeEdgeOuterHalfWidthMeters(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t edgeIndex,
    const std::array<std::uint32_t, 2>& incidentTriangles,
    const std::vector<std::array<std::uint32_t, 3>>& triangleEdgeIndices, double planetRadiusMeters) noexcept {
    const auto& edge = grid.edges[edgeIndex];
    const glm::dvec3 midpointUnit = glm::normalize(toDoubleVector3(edge.midpointDirection));
    double minimumDistanceMeters = std::numeric_limits<double>::max();

    for (const std::uint32_t triangleIndex : incidentTriangles) {
        if (triangleIndex == invalidTopologyIndex) {
            continue;
        }
        const auto& triangle = grid.triangles[triangleIndex];
        const glm::dvec3 circumcenterUnit = glm::normalize(toDoubleVector3(triangle.circumcenterDirection));
        for (std::size_t sideSlot = 0U; sideSlot < 3U; ++sideSlot) {
            if (triangleEdgeIndices[triangleIndex][sideSlot] == edgeIndex) {
                continue;
            }
            const glm::dvec3 startVertex =
                glm::normalize(toDoubleVector3(grid.cellDirections[triangle.vertexIndices[sideSlot]]));
            const glm::dvec3 endVertex =
                glm::normalize(toDoubleVector3(grid.cellDirections[triangle.vertexIndices[(sideSlot + 1U) % 3U]]));
            minimumDistanceMeters =
                std::min(minimumDistanceMeters, computeSphericalDistanceToGreatCircleMeters(
                                                    circumcenterUnit, startVertex, endVertex, planetRadiusMeters));
            minimumDistanceMeters = std::min(
                minimumDistanceMeters,
                computeSphericalDistanceToGreatCircleMeters(midpointUnit, startVertex, endVertex, planetRadiusMeters));
        }
    }
    if (!std::isfinite(minimumDistanceMeters) || minimumDistanceMeters > 0.5 * planetRadiusMeters) {
        return 0.0;
    }
    return maximumEdgeInradiusFootprintFraction * minimumDistanceMeters;
}

[[nodiscard]] inline double computeMinimumNeighborArcRadians(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                             std::uint32_t columnIndex) noexcept {
    double minimumArc = std::numbers::pi;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
        minimumArc = std::min(minimumArc, grid.edges[edgeIndex].centerArcRadians);
    }
    return minimumArc;
}

inline void populateTriangleEdgeTopology(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                         std::vector<std::array<std::uint32_t, 3>>& triangleEdgeIndices,
                                         std::vector<std::array<std::uint32_t, 2>>& edgeIncidentTriangles) {
    const std::size_t triangleCount = grid.triangles.size();
    const std::size_t edgeCount = grid.edges.size();
    triangleEdgeIndices.assign(triangleCount, {invalidTopologyIndex, invalidTopologyIndex, invalidTopologyIndex});
    edgeIncidentTriangles.assign(edgeCount, {invalidTopologyIndex, invalidTopologyIndex});
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const auto& triangle = grid.triangles[triangleIndex];
        for (std::size_t sideSlot = 0U; sideSlot < 3U; ++sideSlot) {
            const std::uint32_t edgeIndex = findVoronoiEdgeIndex(grid, triangle.vertexIndices[sideSlot],
                                                                 triangle.vertexIndices[(sideSlot + 1U) % 3U]);
            triangleEdgeIndices[triangleIndex][sideSlot] = edgeIndex;
            if (edgeIndex < edgeCount) {
                if (edgeIncidentTriangles[edgeIndex][0] == invalidTopologyIndex) {
                    edgeIncidentTriangles[edgeIndex][0] = static_cast<std::uint32_t>(triangleIndex);
                } else {
                    edgeIncidentTriangles[edgeIndex][1] = static_cast<std::uint32_t>(triangleIndex);
                }
            }
        }
    }
}

inline void markConnectedFaultJunctions(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                        PlanetaryTectonicRelief& relief) {
    const std::size_t triangleCount = grid.triangles.size();
    const std::size_t edgeCount = relief.edges.size();
    relief.triangleHasActiveEdges.assign(triangleCount, 0U);
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const auto& triangleEdges = relief.triangleEdgeIndices[triangleIndex];
        bool anyActive = false;
        for (const std::uint32_t edgeIndex : triangleEdges) {
            if (edgeIndex < edgeCount && relief.edges[edgeIndex].ridgeAmplitudeMeters > 1.0) {
                anyActive = true;
                break;
            }
        }
        relief.triangleHasActiveEdges[triangleIndex] = anyActive ? 1U : 0U;
        if (!anyActive) {
            continue;
        }
        const glm::dvec3 circumcenterUnit =
            glm::normalize(toDoubleVector3(grid.triangles[triangleIndex].circumcenterDirection));
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            const std::uint32_t edgeIndex = triangleEdges[slot];
            if (edgeIndex >= edgeCount || !(relief.edges[edgeIndex].ridgeAmplitudeMeters > 1.0)) {
                continue;
            }
            const auto regime = relief.edges[edgeIndex].dominantRegime;
            double amplitudeSum = relief.edges[edgeIndex].ridgeAmplitudeMeters;
            std::uint32_t sameRegimeCount = 1U;
            for (std::size_t otherSlot = 0U; otherSlot < 3U; ++otherSlot) {
                if (otherSlot == slot) {
                    continue;
                }
                const std::uint32_t otherEdge = triangleEdges[otherSlot];
                if (otherEdge < edgeCount && relief.edges[otherEdge].ridgeAmplitudeMeters > 1.0 &&
                    relief.edges[otherEdge].dominantRegime == regime) {
                    amplitudeSum += relief.edges[otherEdge].ridgeAmplitudeMeters;
                    ++sameRegimeCount;
                }
            }
            if (sameRegimeCount > 1U) {
                const double vertexAmplitude = amplitudeSum / static_cast<double>(sameRegimeCount);
                const auto& gridEdge = grid.edges[edgeIndex];
                const double dotStart = glm::dot(circumcenterUnit, toDoubleVector3(gridEdge.voronoiStartDirection));
                const double dotEnd = glm::dot(circumcenterUnit, toDoubleVector3(gridEdge.voronoiEndDirection));
                if (dotStart >= dotEnd) {
                    relief.edges[edgeIndex].startConnected = true;
                    relief.edges[edgeIndex].startVertexAmplitudeMeters = vertexAmplitude;
                } else {
                    relief.edges[edgeIndex].endConnected = true;
                    relief.edges[edgeIndex].endVertexAmplitudeMeters = vertexAmplitude;
                }
            }
        }
    }
}

} // namespace derivean::engine::tectonicRelief
