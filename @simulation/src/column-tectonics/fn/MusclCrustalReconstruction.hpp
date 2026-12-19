#pragma once

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Second-order unstructured finite-volume MUSCL reconstruction on VoronoiSphereGrid using exact Green-Gauss surface
// gradients and the Barth & Jespersen (1989) monotonic slope limiter (strict discrete maximum principle: guarantees
// zero new extrema and zero negative undershoot while dramatically reducing numerical smearing of continental shelves
// relative to first-order upwind over thousands of deep-time steps).
struct LimitedScalarGradient {
    std::vector<core::Vector3Double> limitedGradientPerMeter;

    void compute(const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellValues) {
        const std::uint32_t cellCount = grid.totalCellCount;
        limitedGradientPerMeter.assign(cellCount, core::Vector3Double{});
        if (cellCount == 0U) {
            return;
        }

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double selfValue = cellValues[cellIndex];
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];

            double minimumValue = selfValue;
            double maximumValue = selfValue;
            core::Vector3Double gradient{};
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const bool isFirst = (edge.firstCellIndex == cellIndex);
                const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double neighborValue = cellValues[neighborIndex];
                minimumValue = std::min(minimumValue, neighborValue);
                maximumValue = std::max(maximumValue, neighborValue);
                gradient = core::addVectors(
                    gradient, core::scaleVector(tangent, 0.5 * (neighborValue - selfValue) * edge.edgeLengthMeters));
            }
            if (!(maximumValue > minimumValue)) {
                continue;
            }
            gradient = core::scaleVector(gradient, 1.0 / area);
            const auto& normal = grid.cellDirections[cellIndex];
            gradient =
                core::subtractVectors(gradient, core::scaleVector(normal, core::computeDotProduct(gradient, normal)));

            // Barth & Jespersen (1989) monotonic limiter: enforce q_face in [minimumValue, maximumValue] on all faces.
            double limiter = 1.0;
            const double allowedUp = maximumValue - selfValue;
            const double allowedDown = minimumValue - selfValue;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const bool isFirst = (edge.firstCellIndex == cellIndex);
                const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double faceIncrement =
                    0.5 * edge.centerDistanceMeters * core::computeDotProduct(gradient, tangent);
                if (faceIncrement > 1.0e-30) {
                    limiter = std::min(limiter, allowedUp / faceIncrement);
                } else if (faceIncrement < -1.0e-30) {
                    limiter = std::min(limiter, allowedDown / faceIncrement);
                }
            }
            limiter = std::clamp(limiter, 0.0, 1.0);
            limitedGradientPerMeter[cellIndex] = core::scaleVector(gradient, limiter);
        }
    }

    [[nodiscard]] double evaluateFaceValue(const world::voronoiSphere::VoronoiSphereEdge& edge,
                                           std::uint32_t upwindCellIndex, double upwindCellValue) const noexcept {
        const auto& tangent =
            (edge.firstCellIndex == upwindCellIndex) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
        const double increment = 0.5 * edge.centerDistanceMeters *
                                 core::computeDotProduct(limitedGradientPerMeter[upwindCellIndex], tangent);
        return std::max(0.0, upwindCellValue + increment);
    }
};

} // namespace derivean::simulation::columnTectonics
