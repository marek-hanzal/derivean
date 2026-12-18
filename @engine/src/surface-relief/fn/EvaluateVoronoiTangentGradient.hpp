#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

struct LocalTangentGradient {
    double eastGradient = 0.0;
    double northGradient = 0.0;
    bool valid = false;
};

[[nodiscard]] inline glm::dvec3 toDoubleVector3(const core::Vector3Double& vector) noexcept {
    return glm::dvec3{vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

template <typename Callback>
inline void forEachValidVoronoiNeighbor(const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t cellIndex,
                                        std::size_t cellCount, bool hasDirectNeighborTable,
                                        Callback&& visitNeighbor) noexcept {
    const std::uint32_t neighborCount = std::min<std::uint32_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
    if (hasDirectNeighborTable) {
        const auto& neighbors = grid.cellNeighborIndices[cellIndex];
        for (std::uint32_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = neighbors[slot];
            if (neighborIndex < cellCount) {
                visitNeighbor(neighborIndex);
            }
        }
        return;
    }
    for (std::uint32_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        if (edgeIndex >= grid.edges.size()) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
        if (neighborIndex < cellCount) {
            visitNeighbor(neighborIndex);
        }
    }
}

// Evaluates the inverse-distance-squared weighted least-squares spherical surface gradient of a scalar field
// in the cell's local orthonormal (east, north) tangent basis.
[[nodiscard]] inline LocalTangentGradient evaluateVoronoiScalarTangentGradient(
    const world::voronoiSphere::VoronoiSphereGrid& grid, double meanSurfaceRadiusMeters, std::size_t cellIndex,
    std::span<const double> scalarValues, bool hasDirectNeighborTable) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellIndex >= cellCount || scalarValues.size() != cellCount || !(meanSurfaceRadiusMeters > 0.0)) {
        return {};
    }
    const glm::dvec3 normalUnit = toDoubleVector3(grid.cellDirections[cellIndex]);
    const glm::dvec3 eastUnit = toDoubleVector3(grid.cellEastTangents[cellIndex]);
    const glm::dvec3 northUnit = toDoubleVector3(grid.cellNorthTangents[cellIndex]);
    const double centerValue = scalarValues[cellIndex];

    double matrixEastEast = 0.0;
    double matrixEastNorth = 0.0;
    double matrixNorthNorth = 0.0;
    double rightHandEast = 0.0;
    double rightHandNorth = 0.0;

    forEachValidVoronoiNeighbor(
        grid, cellIndex, cellCount, hasDirectNeighborTable, [&](std::uint32_t neighborIndex) noexcept {
            const glm::dvec3 neighborUnit = toDoubleVector3(grid.cellDirections[neighborIndex]);
            const glm::dvec3 tangentOffsetMeters =
                meanSurfaceRadiusMeters * (neighborUnit - normalUnit * glm::dot(neighborUnit, normalUnit));
            const double offsetEastMeters = glm::dot(tangentOffsetMeters, eastUnit);
            const double offsetNorthMeters = glm::dot(tangentOffsetMeters, northUnit);
            const double squaredDistanceMeters =
                offsetEastMeters * offsetEastMeters + offsetNorthMeters * offsetNorthMeters;
            if (!(squaredDistanceMeters > 1.0)) {
                return;
            }
            const double weight = 1.0 / squaredDistanceMeters;
            const double deltaValue = scalarValues[neighborIndex] - centerValue;
            matrixEastEast += weight * offsetEastMeters * offsetEastMeters;
            matrixEastNorth += weight * offsetEastMeters * offsetNorthMeters;
            matrixNorthNorth += weight * offsetNorthMeters * offsetNorthMeters;
            rightHandEast += weight * offsetEastMeters * deltaValue;
            rightHandNorth += weight * offsetNorthMeters * deltaValue;
        });

    const double determinant = matrixEastEast * matrixNorthNorth - matrixEastNorth * matrixEastNorth;
    if (!(determinant > 1.0e-18)) {
        return {};
    }
    return LocalTangentGradient{
        .eastGradient = (matrixNorthNorth * rightHandEast - matrixEastNorth * rightHandNorth) / determinant,
        .northGradient = (matrixEastEast * rightHandNorth - matrixEastNorth * rightHandEast) / determinant,
        .valid = true,
    };
}

} // namespace derivean::engine::surfaceExplorer
