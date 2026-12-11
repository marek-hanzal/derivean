#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "math/schema/Vector3Double.hpp"
#include "secular-thermal/schema/CompactConvectionEdge.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>

namespace derivean::simulation::secularThermal {

// Single-owner Perot (2000) / Ringler et al. (2010) finite-volume cell-center tangent velocity reconstruction
// from orthogonal SCVT edge normal velocities:
//   u_i = proj_{T_i}(A_i^{-1} * sum_{e in E_i} 0.5 * d_e * L_e * u_e * n_e)
// Shared bit-identically by velocity field commits and local Prandtl eddy diffusivity evaluation.
// Returns false without relying on partial outputs if any edge velocity, weight, or speed is non-finite.
[[nodiscard]] inline bool reconstructCellTangentVelocitiesFromEdgeVelocities(
    const sphere::VoronoiSphereGrid& grid, std::span<const CompactConvectionEdge> compactEdges,
    std::span<const double> edgeHorizontalVelocitiesMetersPerSecond,
    std::span<math::Vector3Double> cellTangentVelocitiesOut, std::span<double> cellHorizontalSpeedsOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = compactEdges.size();
    if (cellCount == 0U || edgeCount != grid.edges.size() ||
        edgeHorizontalVelocitiesMetersPerSecond.size() != edgeCount || cellTangentVelocitiesOut.size() != cellCount ||
        cellHorizontalSpeedsOut.size() != cellCount) {
        return false;
    }

    std::fill(cellTangentVelocitiesOut.begin(), cellTangentVelocitiesOut.end(), math::Vector3Double{0.0, 0.0, 0.0});
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& compactEdge = compactEdges[edgeIndex];
        const double edgeVelocity = edgeHorizontalVelocitiesMetersPerSecond[edgeIndex];
        const double vectorWeight = 0.5 * edge.centerDistanceMeters * compactEdge.edgeLengthMeters * edgeVelocity;
        if (!std::isfinite(edgeVelocity) || !std::isfinite(vectorWeight)) {
            return false;
        }
        cellTangentVelocitiesOut[compactEdge.firstCellIndex] =
            math::addVectors(cellTangentVelocitiesOut[compactEdge.firstCellIndex],
                             math::scaleVector(edge.outwardTangentFromFirst, vectorWeight));
        cellTangentVelocitiesOut[compactEdge.secondCellIndex] =
            math::addVectors(cellTangentVelocitiesOut[compactEdge.secondCellIndex],
                             math::scaleVector(edge.outwardTangentFromSecond, -vectorWeight));
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto rawVelocity =
            math::scaleVector(cellTangentVelocitiesOut[cellIndex], grid.cellInverseAreasPerSquareMeter[cellIndex]);
        const auto tangentVelocity = math::projectOntoTangentPlane(rawVelocity, grid.cellDirections[cellIndex]);
        const double speed = math::computeVectorLength(tangentVelocity);
        if (!std::isfinite(tangentVelocity.coordinateX) || !std::isfinite(tangentVelocity.coordinateY) ||
            !std::isfinite(tangentVelocity.coordinateZ) || !std::isfinite(speed)) {
            return false;
        }
        cellTangentVelocitiesOut[cellIndex] = tangentVelocity;
        cellHorizontalSpeedsOut[cellIndex] = speed;
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
