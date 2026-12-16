#include "surface-flow-patch/fn/BuildWorldSurfaceFlowTileGraph.hpp"

#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

std::expected<simulation::surfaceFlow::SurfaceFlowGraph, std::string> buildWorldSurfaceFlowTileGraph(
    const WorldSurfaceFlowTileKey& tileKey, std::uint32_t gridSideCells, double planetRadiusMeters,
    double tileStrideMeters) {
    if (gridSideCells < 2U || !std::isfinite(planetRadiusMeters) || !(planetRadiusMeters > 0.0) ||
        !std::isfinite(tileStrideMeters) || !(tileStrideMeters > 0.0)) {
        return std::unexpected("World surface-flow tile graph requires valid dimensions and positive planet radius");
    }

    const std::size_t side = gridSideCells;
    const std::size_t cornerStride = side + 1U;
    const std::size_t cellCount = side * side;
    const double inverseSide = 1.0 / static_cast<double>(side);

    std::vector<glm::dvec3> cornerPositions(cornerStride * cornerStride);
    for (std::size_t cornerRow = 0U; cornerRow <= side; ++cornerRow) {
        const double verticalFraction = static_cast<double>(cornerRow) * inverseSide;
        for (std::size_t cornerColumn = 0U; cornerColumn <= side; ++cornerColumn) {
            const double horizontalFraction = static_cast<double>(cornerColumn) * inverseSide;
            cornerPositions[cornerRow * cornerStride + cornerColumn] =
                computeWorldSurfaceFlowTileDirectionAtFractions(tileKey, horizontalFraction, verticalFraction,
                                                                planetRadiusMeters, tileStrideMeters) *
                planetRadiusMeters;
        }
    }

    std::vector<glm::dvec3> cellCenters(cellCount);
    simulation::surfaceFlow::SurfaceFlowGraph graph{};
    graph.cellAreasSquareMeters.resize(cellCount);
    for (std::size_t row = 0U; row < side; ++row) {
        for (std::size_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = row * side + column;
            cellCenters[cellIndex] = computeWorldSurfaceFlowTileCellDirection(
                                         tileKey, static_cast<std::uint32_t>(row), static_cast<std::uint32_t>(column),
                                         gridSideCells, planetRadiusMeters, tileStrideMeters) *
                                     planetRadiusMeters;

            const glm::dvec3 northWest = cornerPositions[row * cornerStride + column];
            const glm::dvec3 northEast = cornerPositions[row * cornerStride + (column + 1U)];
            const glm::dvec3 southWest = cornerPositions[(row + 1U) * cornerStride + column];
            const glm::dvec3 southEast = cornerPositions[(row + 1U) * cornerStride + (column + 1U)];
            const double firstTriangleArea =
                0.5 * glm::length(glm::cross(northEast - northWest, southWest - northWest));
            const double secondTriangleArea =
                0.5 * glm::length(glm::cross(southEast - northEast, southWest - northEast));
            graph.cellAreasSquareMeters[cellIndex] = std::max(firstTriangleArea + secondTriangleArea, 1.0e-6);
        }
    }

    graph.edges.reserve(2U * side * (side - 1U));
    for (std::size_t row = 0U; row < side; ++row) {
        for (std::size_t column = 0U; column < side; ++column) {
            const std::size_t firstIndex = row * side + column;
            if (column + 1U < side) {
                const std::size_t secondIndex = firstIndex + 1U;
                const glm::dvec3 northCorner = cornerPositions[row * cornerStride + (column + 1U)];
                const glm::dvec3 southCorner = cornerPositions[(row + 1U) * cornerStride + (column + 1U)];
                graph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{
                    .firstCellIndex = static_cast<std::uint32_t>(firstIndex),
                    .secondCellIndex = static_cast<std::uint32_t>(secondIndex),
                    .edgeLengthMeters = std::max(glm::length(southCorner - northCorner), 1.0e-6),
                    .centerDistanceMeters =
                        std::max(glm::length(cellCenters[secondIndex] - cellCenters[firstIndex]), 1.0e-6),
                });
            }
            if (row + 1U < side) {
                const std::size_t secondIndex = firstIndex + side;
                const glm::dvec3 westCorner = cornerPositions[(row + 1U) * cornerStride + column];
                const glm::dvec3 eastCorner = cornerPositions[(row + 1U) * cornerStride + (column + 1U)];
                graph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{
                    .firstCellIndex = static_cast<std::uint32_t>(firstIndex),
                    .secondCellIndex = static_cast<std::uint32_t>(secondIndex),
                    .edgeLengthMeters = std::max(glm::length(eastCorner - westCorner), 1.0e-6),
                    .centerDistanceMeters =
                        std::max(glm::length(cellCenters[secondIndex] - cellCenters[firstIndex]), 1.0e-6),
                });
            }
        }
    }

    if (auto adjacency = simulation::surfaceFlow::buildSurfaceFlowAdjacency(graph); !adjacency) {
        return std::unexpected(std::move(adjacency.error()));
    }
    return graph;
}

} // namespace derivean::engine::surfaceFlowPatch
