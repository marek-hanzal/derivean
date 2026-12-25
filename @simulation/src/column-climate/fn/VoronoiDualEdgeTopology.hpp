#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate {

// Canonical dual-triangle endpoints and tangent geometry for one VoronoiSphereEdge, oriented counter-clockwise around
// edge.firstCellIndex (so edge.cellIncidentEdgeSigns[cell][slot] == +1 traverses start -> end counter-clockwise).
struct VoronoiDualEdgeGeometry {
    std::uint32_t counterClockwiseStartTriangleIndex = 0U;
    std::uint32_t counterClockwiseEndTriangleIndex = 0U;
    core::Vector3Double counterClockwiseUnitTangent{};
    double deltaSineLatitudeStartMinusEnd = 0.0;
    double edgeLengthOverCenterDistance = 0.0;
};

struct VoronoiDualEdgeTopology {
    std::vector<VoronoiDualEdgeGeometry> edges;
};

// Thread-safe cached lookup mapping every Voronoi edge to its counter-clockwise-ordered dual Delaunay triangles.
[[nodiscard]] inline std::shared_ptr<const VoronoiDualEdgeTopology> acquireVoronoiDualEdgeTopology(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<VoronoiDualEdgeTopology>(grid, [&]() {
        auto topology = std::make_shared<VoronoiDualEdgeTopology>();
        const std::size_t edgeCount = grid.edges.size();
        topology->edges.resize(edgeCount);

        constexpr std::uint32_t invalidTriangleIndex = std::numeric_limits<std::uint32_t>::max();
        std::vector<std::uint32_t> firstTriangle(edgeCount, invalidTriangleIndex);
        std::vector<std::uint32_t> secondTriangle(edgeCount, invalidTriangleIndex);

        const std::uint32_t triangleCount = static_cast<std::uint32_t>(grid.triangles.size());
        for (std::uint32_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
            const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
            for (std::uint32_t edgeSlot = 0U; edgeSlot < 3U; ++edgeSlot) {
                const std::uint32_t firstVertex = std::min(vertices[edgeSlot], vertices[(edgeSlot + 1U) % 3U]);
                const std::uint32_t secondVertex = std::max(vertices[edgeSlot], vertices[(edgeSlot + 1U) % 3U]);
                const std::uint8_t incidentCount = grid.cellPolygonVertexCounts[firstVertex];
                for (std::uint8_t slot = 0U; slot < incidentCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[firstVertex][slot];
                    const auto& edge = grid.edges[edgeIndex];
                    if (edge.firstCellIndex == firstVertex && edge.secondCellIndex == secondVertex) {
                        if (firstTriangle[edgeIndex] == invalidTriangleIndex) {
                            firstTriangle[edgeIndex] = triangleIndex;
                        } else if (secondTriangle[edgeIndex] == invalidTriangleIndex &&
                                   firstTriangle[edgeIndex] != triangleIndex) {
                            secondTriangle[edgeIndex] = triangleIndex;
                        }
                        break;
                    }
                }
            }
        }

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t triangleAlpha = firstTriangle[edgeIndex];
            const std::uint32_t triangleBeta = secondTriangle[edgeIndex];
            if (triangleAlpha == invalidTriangleIndex || triangleBeta == invalidTriangleIndex) {
                continue;
            }
            const core::Vector3Double& centerAlpha = grid.triangles[triangleAlpha].circumcenterDirection;
            const core::Vector3Double& centerBeta = grid.triangles[triangleBeta].circumcenterDirection;
            const core::Vector3Double cellChord = core::subtractVectors(grid.cellDirections[edge.secondCellIndex],
                                                                        grid.cellDirections[edge.firstCellIndex]);
            const core::Vector3Double counterClockwiseHint =
                core::computeCrossProduct(edge.midpointDirection, cellChord);
            const core::Vector3Double edgeChord = core::subtractVectors(centerBeta, centerAlpha);
            const bool alphaToBetaIsCounterClockwise = core::computeDotProduct(counterClockwiseHint, edgeChord) >= 0.0;

            const std::uint32_t startIndex = alphaToBetaIsCounterClockwise ? triangleAlpha : triangleBeta;
            const std::uint32_t endIndex = alphaToBetaIsCounterClockwise ? triangleBeta : triangleAlpha;
            const core::Vector3Double& startDirection = grid.triangles[startIndex].circumcenterDirection;
            const core::Vector3Double& endDirection = grid.triangles[endIndex].circumcenterDirection;
            const core::Vector3Double tangentVector = core::normalizeVector(core::projectOntoTangentPlane(
                core::subtractVectors(endDirection, startDirection), edge.midpointDirection));

            topology->edges[edgeIndex] = VoronoiDualEdgeGeometry{
                .counterClockwiseStartTriangleIndex = startIndex,
                .counterClockwiseEndTriangleIndex = endIndex,
                .counterClockwiseUnitTangent = tangentVector,
                .deltaSineLatitudeStartMinusEnd = startDirection.coordinateY - endDirection.coordinateY,
                .edgeLengthOverCenterDistance = edge.edgeArcRadians / std::max(edge.centerArcRadians, 1.0e-12),
            };
        }
        return topology;
    });
}

// Exact 2x2 least-squares surface tangent gradient grad_s(field) [field_units / m] on a Voronoi cell 1-ring.
inline void computeCellSurfaceTangentGradient(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const double> scalarField, std::size_t cellIndex,
                                              double& gradientEastOut, double& gradientNorthOut) noexcept {
    const core::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
    const core::Vector3Double& eastTangent = grid.cellEastTangents[cellIndex];
    const core::Vector3Double& northTangent = grid.cellNorthTangents[cellIndex];
    const double selfValue = scalarField[cellIndex];
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);

    double sumEastEast = 0.0;
    double sumEastNorth = 0.0;
    double sumNorthNorth = 0.0;
    double rightEast = 0.0;
    double rightNorth = 0.0;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= grid.totalCellCount) {
            continue;
        }
        const core::Vector3Double chord = core::subtractVectors(grid.cellDirections[neighborIndex], centerDirection);
        const double deltaEastMeters = core::computeDotProduct(chord, eastTangent) * planetRadiusMeters;
        const double deltaNorthMeters = core::computeDotProduct(chord, northTangent) * planetRadiusMeters;
        const double deltaValue = scalarField[neighborIndex] - selfValue;
        sumEastEast += deltaEastMeters * deltaEastMeters;
        sumEastNorth += deltaEastMeters * deltaNorthMeters;
        sumNorthNorth += deltaNorthMeters * deltaNorthMeters;
        rightEast += deltaValue * deltaEastMeters;
        rightNorth += deltaValue * deltaNorthMeters;
    }

    const double determinant = sumEastEast * sumNorthNorth - sumEastNorth * sumEastNorth;
    if (determinant > 1.0e-12) {
        gradientEastOut = (sumNorthNorth * rightEast - sumEastNorth * rightNorth) / determinant;
        gradientNorthOut = (sumEastEast * rightNorth - sumEastNorth * rightEast) / determinant;
    } else {
        gradientEastOut = 0.0;
        gradientNorthOut = 0.0;
    }
}

// Reconstructs cell-centered tangent transport vector (east, north) [m^2/s] from exact outward Voronoi edge volume
// fluxes Q_e [m^3/s] via area-weighted Voronoi flux-moment least squares (Perot 2000 JCP 159; exact for uniform flow
// on irregular pentagons and hexagons).
inline void reconstructCellTransportFromEdgeFluxes(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                   std::span<const double> edgeVolumeFluxCubicMetersPerSecond,
                                                   std::size_t cellIndex, double& transportEastOut,
                                                   double& transportNorthOut) noexcept {
    const core::Vector3Double& eastTangent = grid.cellEastTangents[cellIndex];
    const core::Vector3Double& northTangent = grid.cellNorthTangents[cellIndex];
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);

    double matrixEastEast = 0.0;
    double matrixEastNorth = 0.0;
    double matrixNorthNorth = 0.0;
    double rightEast = 0.0;
    double rightNorth = 0.0;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        const std::int8_t incidentSign = grid.cellIncidentEdgeSigns[cellIndex][slot];
        const auto& edge = grid.edges[edgeIndex];
        const core::Vector3Double& outwardNormal =
            (incidentSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
        const double normalEast = core::computeDotProduct(outwardNormal, eastTangent);
        const double normalNorth = core::computeDotProduct(outwardNormal, northTangent);
        const double edgeLengthMeters = std::max(edge.edgeArcRadians * planetRadiusMeters, 1.0e-12);
        const double centerDistanceMeters = std::max(edge.centerArcRadians * planetRadiusMeters, 1.0e-12);
        const double momentWeight = edgeLengthMeters * centerDistanceMeters;
        const double signedOutwardFlux =
            static_cast<double>(incidentSign) * edgeVolumeFluxCubicMetersPerSecond[edgeIndex];

        matrixEastEast += momentWeight * normalEast * normalEast;
        matrixEastNorth += momentWeight * normalEast * normalNorth;
        matrixNorthNorth += momentWeight * normalNorth * normalNorth;
        rightEast += centerDistanceMeters * signedOutwardFlux * normalEast;
        rightNorth += centerDistanceMeters * signedOutwardFlux * normalNorth;
    }

    const double determinant = matrixEastEast * matrixNorthNorth - matrixEastNorth * matrixEastNorth;
    if (determinant > 1.0e-12) {
        transportEastOut = (matrixNorthNorth * rightEast - matrixEastNorth * rightNorth) / determinant;
        transportNorthOut = (matrixEastEast * rightNorth - matrixEastNorth * rightEast) / determinant;
    } else {
        transportEastOut = 0.0;
        transportNorthOut = 0.0;
    }
}

// Assembles the area-weighted screened Helmholtz M-matrix system on a VoronoiSphereGrid:
//   (A_i + L^2 * sum_{e} (L_e / d_e)) * u_i - L^2 * sum_{e} (L_e / d_e) * u_j = A_i * source_i.
inline void assembleScreenedHelmholtzVoronoiSystem(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                   const VoronoiDualEdgeTopology& topology,
                                                   double smoothingLengthMeters, std::span<const double> sourceField,
                                                   SparseVoronoiLinearSystem& systemOut) {
    const std::uint32_t cellCount = grid.totalCellCount;
    systemOut.rows.resize(cellCount);
    systemOut.rightHandSide.resize(cellCount);
    const double lengthSquared = std::max(smoothingLengthMeters, 0.0) * std::max(smoothingLengthMeters, 0.0);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& row = systemOut.rows[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        row.neighborCount = neighborCount;
        double diagonalSum = cellArea;
        for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
            if (slot >= neighborCount) {
                row.neighborCellIndices[slot] = cellIndex;
                row.offDiagonalWeights[slot] = 0.0;
                continue;
            }
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double conductance = lengthSquared * topology.edges[edgeIndex].edgeLengthOverCenterDistance;
            row.neighborCellIndices[slot] = neighborIndex;
            row.offDiagonalWeights[slot] = -conductance;
            diagonalSum += conductance;
        }
        row.diagonalWeight = diagonalSum;
        systemOut.rightHandSide[cellIndex] = cellArea * sourceField[cellIndex];
    }
}

} // namespace derivean::simulation::columnClimate
