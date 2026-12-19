#pragma once

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Computes the rotationally isotropic, exact Killing-invariant 2D symmetric surface strain-rate second invariant
// eps_dot_II on every Voronoi column using an orthographic tangent least-squares gradient of (v_j - cos(theta) * v_i)
// against x'_j = R * (r_j - cos(theta) * r_i). For any rigid-body rotation v = omega x (R * r) on S^2 at any mesh
// coarseness, v_j - cos(theta) * v_i == omega x x'_j is identically antisymmetric in T_x S^2, yielding exact zero
// symmetric strain rate to floating-point machine precision while detecting convergence, divergence, and transform
// shear.
inline void computeCellStrainRateSecondInvariant(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                 std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
                                                 std::vector<double>& outCellStrainRatePerSecond,
                                                 core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    outCellStrainRatePerSecond.assign(cellCount, 0.0);
    const double radiusMeters = std::max(grid.planetRadiusMeters, 1.0);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& normalSelf = grid.cellDirections[cellIndex];
                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const auto& velocitySelf = plateVelocity3dMetersPerSecond[cellIndex];
                const double selfEast = core::computeDotProduct(velocitySelf, east);
                const double selfNorth = core::computeDotProduct(velocitySelf, north);

                double gramEastEast = 0.0;
                double gramEastNorth = 0.0;
                double gramNorthNorth = 0.0;
                double rightEastEast = 0.0;
                double rightEastNorth = 0.0;
                double rightNorthEast = 0.0;
                double rightNorthNorth = 0.0;

                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t neighborIndex =
                        (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                    const auto& normalNeighbor = grid.cellDirections[neighborIndex];
                    const auto& velocityNeighbor = plateVelocity3dMetersPerSecond[neighborIndex];
                    const double cosineAngle = core::computeDotProduct(normalSelf, normalNeighbor);

                    const double displacementEast = radiusMeters * core::computeDotProduct(normalNeighbor, east);
                    const double displacementNorth = radiusMeters * core::computeDotProduct(normalNeighbor, north);
                    const double deltaVelocityEast =
                        core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
                    const double deltaVelocityNorth =
                        core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;

                    gramEastEast += displacementEast * displacementEast;
                    gramEastNorth += displacementEast * displacementNorth;
                    gramNorthNorth += displacementNorth * displacementNorth;

                    rightEastEast += deltaVelocityEast * displacementEast;
                    rightEastNorth += deltaVelocityEast * displacementNorth;
                    rightNorthEast += deltaVelocityNorth * displacementEast;
                    rightNorthNorth += deltaVelocityNorth * displacementNorth;
                }

                const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
                if (!(determinant > 1.0e-12)) {
                    continue;
                }
                const double inverseDeterminant = 1.0 / determinant;
                const double rateEastEast =
                    (gramNorthNorth * rightEastEast - gramEastNorth * rightEastNorth) * inverseDeterminant;
                const double rateEastNorth =
                    (gramEastEast * rightEastNorth - gramEastNorth * rightEastEast) * inverseDeterminant;
                const double rateNorthEast =
                    (gramNorthNorth * rightNorthEast - gramEastNorth * rightNorthNorth) * inverseDeterminant;
                const double rateNorthNorth =
                    (gramEastEast * rightNorthNorth - gramEastNorth * rightNorthEast) * inverseDeterminant;
                const double rateShear = 0.5 * (rateEastNorth + rateNorthEast);
                outCellStrainRatePerSecond[cellIndex] =
                    std::sqrt(0.5 * (rateEastEast * rateEastEast + rateNorthNorth * rateNorthNorth +
                                     2.0 * rateShear * rateShear));
            }
        });
}

} // namespace derivean::simulation::columnTectonics
