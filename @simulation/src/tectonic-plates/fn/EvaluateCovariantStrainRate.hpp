#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::tectonicPlates {

// Evaluates the spherical covariant symmetric 2D horizontal strain-rate invariant sqrt(E11^2 + E22^2 + 2*E12^2)
// at every Voronoi cell via local tangent-plane least squares on deltaU_cov = P_i(u_j - (r_j . r_i) * u_i).
// Because r_j - (r_j . r_i) * r_i lies strictly in the tangent plane of r_i, any 3D rigid-body rotation
// u(r) = omega x r maps to an exact antisymmetric 2x2 tensor L = [[0, -Omega_n], [Omega_n, 0]], so the symmetric
// strain-rate tensor E = 0.5 * (L + L^T) vanishes identically to machine precision while preserving pure stretching
// and pure shear.
[[nodiscard]] inline std::vector<double> evaluateCellCovariantSymmetricStrainRatesPerSecond(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells) {
    const std::size_t cellCount = grid.totalCellCount;
    const double radiusMeters = grid.planetRadiusMeters;
    std::vector<double> cellStrainRatesPerSecond(cellCount, 0.0);
    if (cellCount == 0U || thermalCells.size() != cellCount || radiusMeters <= 0.0) {
        return cellStrainRatesPerSecond;
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellNormal = grid.cellDirections[cellIndex];
        const auto& cellVelocity = thermalCells[cellIndex].mantleHorizontalVelocityMetersPerSecond;
        const math::Vector3Double helperAxis = std::abs(cellNormal.coordinateY) < 0.9
                                                   ? math::Vector3Double{0.0, 1.0, 0.0}
                                                   : math::Vector3Double{1.0, 0.0, 0.0};
        const auto tangentBasisFirst = math::normalizeVector(math::computeCrossProduct(helperAxis, cellNormal));
        const auto tangentBasisSecond = math::computeCrossProduct(cellNormal, tangentBasisFirst);

        double normalMatrix00 = 0.0;
        double normalMatrix01 = 0.0;
        double normalMatrix11 = 0.0;
        double momentVelocity10 = 0.0;
        double momentVelocity11 = 0.0;
        double momentVelocity20 = 0.0;
        double momentVelocity21 = 0.0;

        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborCell = grid.cellNeighborIndices[cellIndex][slot];
            const auto& neighborNormal = grid.cellDirections[neighborCell];
            const double directionCosine = math::computeDotProduct(neighborNormal, cellNormal);
            const auto tangentOffsetMeters = math::scaleVector(
                math::subtractVectors(neighborNormal, math::scaleVector(cellNormal, directionCosine)), radiusMeters);
            const double offsetFirst = math::computeDotProduct(tangentOffsetMeters, tangentBasisFirst);
            const double offsetSecond = math::computeDotProduct(tangentOffsetMeters, tangentBasisSecond);

            const auto covariantVelocityDifference = math::projectOntoTangentPlane(
                math::subtractVectors(thermalCells[neighborCell].mantleHorizontalVelocityMetersPerSecond,
                                      math::scaleVector(cellVelocity, directionCosine)),
                cellNormal);
            const double deltaVelocityFirst = math::computeDotProduct(covariantVelocityDifference, tangentBasisFirst);
            const double deltaVelocitySecond = math::computeDotProduct(covariantVelocityDifference, tangentBasisSecond);

            normalMatrix00 += offsetFirst * offsetFirst;
            normalMatrix01 += offsetFirst * offsetSecond;
            normalMatrix11 += offsetSecond * offsetSecond;
            momentVelocity10 += deltaVelocityFirst * offsetFirst;
            momentVelocity11 += deltaVelocityFirst * offsetSecond;
            momentVelocity20 += deltaVelocitySecond * offsetFirst;
            momentVelocity21 += deltaVelocitySecond * offsetSecond;
        }

        const double determinant = normalMatrix00 * normalMatrix11 - normalMatrix01 * normalMatrix01;
        const double scale = normalMatrix00 + normalMatrix11;
        if (!std::isfinite(determinant) || scale <= 0.0 || determinant <= 1.0e-18 * scale * scale) {
            continue;
        }
        const double inverseDeterminant = 1.0 / determinant;
        const double gradient11 =
            (momentVelocity10 * normalMatrix11 - momentVelocity11 * normalMatrix01) * inverseDeterminant;
        const double gradient12 =
            (momentVelocity11 * normalMatrix00 - momentVelocity10 * normalMatrix01) * inverseDeterminant;
        const double gradient21 =
            (momentVelocity20 * normalMatrix11 - momentVelocity21 * normalMatrix01) * inverseDeterminant;
        const double gradient22 =
            (momentVelocity21 * normalMatrix00 - momentVelocity20 * normalMatrix01) * inverseDeterminant;
        const double symmetricShear12 = 0.5 * (gradient12 + gradient21);

        cellStrainRatesPerSecond[cellIndex] =
            std::sqrt(gradient11 * gradient11 + gradient22 * gradient22 + 2.0 * symmetricShear12 * symmetricShear12);
    }

    return cellStrainRatesPerSecond;
}

// Exact chord normal stretching rate (u_j - u_i) . (r_j - r_i) / |r_j - r_i|^2 along an undirected Voronoi edge.
// Also vanishes identically to machine precision for any 3D rigid-body rotation u(r) = omega x r.
[[nodiscard]] inline double computeEdgeChordNormalStrainRatePerSecond(
    const sphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
    const math::Vector3Double& firstVelocityMetersPerSecond,
    const math::Vector3Double& secondVelocityMetersPerSecond) noexcept {
    const auto& edge = grid.edges[edgeIndex];
    const auto chordMeters = math::scaleVector(
        math::subtractVectors(grid.cellDirections[edge.secondCellIndex], grid.cellDirections[edge.firstCellIndex]),
        grid.planetRadiusMeters);
    const double chordLengthSquared = math::computeDotProduct(chordMeters, chordMeters);
    if (chordLengthSquared <= 0.0) {
        return 0.0;
    }
    const auto velocityDifference = math::subtractVectors(secondVelocityMetersPerSecond, firstVelocityMetersPerSecond);
    return math::computeDotProduct(velocityDifference, chordMeters) / chordLengthSquared;
}

} // namespace derivean::simulation::tectonicPlates
