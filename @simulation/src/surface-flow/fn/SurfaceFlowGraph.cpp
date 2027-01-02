#include "surface-flow/fn/SurfaceFlowGraph.hpp"

#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::surfaceFlow {

std::expected<void, std::string> buildSurfaceFlowAdjacency(SurfaceFlowGraph& graph) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    if (cellCount == 0U) {
        return std::unexpected("Surface-flow graph requires at least one cell");
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = graph.cellAreasSquareMeters[cellIndex];
        if (!std::isfinite(area) || !(area > 0.0)) {
            return std::unexpected(std::format("Surface-flow graph cell {} has invalid area {}", cellIndex, area));
        }
    }

    const std::size_t edgeCount = graph.edges.size();
    std::vector<std::uint32_t> incidenceCounts(cellCount, 0U);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = graph.edges[edgeIndex];
        if (edge.firstCellIndex >= cellCount || edge.secondCellIndex >= cellCount ||
            edge.firstCellIndex == edge.secondCellIndex) {
            return std::unexpected(std::format("Surface-flow graph edge {} has invalid endpoints ({}, {})", edgeIndex,
                                               edge.firstCellIndex, edge.secondCellIndex));
        }
        if (!std::isfinite(edge.edgeLengthMeters) || !(edge.edgeLengthMeters > 0.0) ||
            !std::isfinite(edge.centerDistanceMeters) || !(edge.centerDistanceMeters > 0.0)) {
            return std::unexpected(std::format("Surface-flow graph edge {} has invalid length or distance", edgeIndex));
        }
        ++incidenceCounts[edge.firstCellIndex];
        ++incidenceCounts[edge.secondCellIndex];
    }

    graph.cellEdgeOffsets.assign(cellCount + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        graph.cellEdgeOffsets[cellIndex + 1U] = graph.cellEdgeOffsets[cellIndex] + incidenceCounts[cellIndex];
    }

    const std::size_t totalIncidences = graph.cellEdgeOffsets.back();
    graph.cellEdgeIndices.assign(totalIncidences, 0U);
    graph.cellEdgeSigns.assign(totalIncidences, 0);

    std::vector<std::uint32_t> writeCursor = graph.cellEdgeOffsets;
    for (std::uint32_t edgeIndex = 0U; edgeIndex < static_cast<std::uint32_t>(edgeCount); ++edgeIndex) {
        const auto& edge = graph.edges[edgeIndex];
        const std::uint32_t firstSlot = writeCursor[edge.firstCellIndex]++;
        graph.cellEdgeIndices[firstSlot] = edgeIndex;
        graph.cellEdgeSigns[firstSlot] = 1;

        const std::uint32_t secondSlot = writeCursor[edge.secondCellIndex]++;
        graph.cellEdgeIndices[secondSlot] = edgeIndex;
        graph.cellEdgeSigns[secondSlot] = -1;
    }
    return {};
}

std::expected<void, std::string> validateSurfaceFlowGraph(const SurfaceFlowGraph& graph) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    if (cellCount == 0U) {
        return std::unexpected("Surface-flow graph requires at least one cell");
    }
    if (graph.cellEdgeOffsets.size() != cellCount + 1U ||
        graph.cellEdgeOffsets.back() != graph.cellEdgeIndices.size() ||
        graph.cellEdgeSigns.size() != graph.cellEdgeIndices.size() ||
        graph.cellEdgeIndices.size() != graph.edges.size() * 2U) {
        return std::unexpected("Surface-flow graph adjacency table is missing or inconsistent");
    }
    return {};
}

std::expected<SurfaceFlowGraph, std::string> buildRegularGridSurfaceFlowGraph(std::uint32_t widthCells,
                                                                              std::uint32_t heightCells,
                                                                              double cellSpacingMeters) {
    if (widthCells == 0U || heightCells == 0U || !std::isfinite(cellSpacingMeters) || !(cellSpacingMeters > 0.0)) {
        return std::unexpected("Regular surface-flow grid requires positive dimensions and cell spacing");
    }
    const std::size_t totalCells = static_cast<std::size_t>(widthCells) * static_cast<std::size_t>(heightCells);
    const std::size_t horizontalEdges =
        static_cast<std::size_t>(widthCells - 1U) * static_cast<std::size_t>(heightCells);
    const std::size_t verticalEdges = static_cast<std::size_t>(widthCells) * static_cast<std::size_t>(heightCells - 1U);

    SurfaceFlowGraph graph{};
    graph.cellAreasSquareMeters.assign(totalCells, cellSpacingMeters * cellSpacingMeters);
    graph.edges.reserve(horizontalEdges + verticalEdges);

    for (std::uint32_t row = 0U; row < heightCells; ++row) {
        for (std::uint32_t column = 0U; column < widthCells; ++column) {
            const std::uint32_t cellIndex = row * widthCells + column;
            if (column + 1U < widthCells) {
                graph.edges.push_back(SurfaceFlowEdge{
                    .firstCellIndex = cellIndex,
                    .secondCellIndex = cellIndex + 1U,
                    .edgeLengthMeters = cellSpacingMeters,
                    .centerDistanceMeters = cellSpacingMeters,
                });
            }
            if (row + 1U < heightCells) {
                graph.edges.push_back(SurfaceFlowEdge{
                    .firstCellIndex = cellIndex,
                    .secondCellIndex = cellIndex + widthCells,
                    .edgeLengthMeters = cellSpacingMeters,
                    .centerDistanceMeters = cellSpacingMeters,
                });
            }
        }
    }

    if (auto built = buildSurfaceFlowAdjacency(graph); !built) {
        return std::unexpected(std::move(built.error()));
    }
    return graph;
}

std::expected<SurfaceFlowGraph, std::string> buildVoronoiSphereSurfaceFlowGraph(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    if (grid.totalCellCount == 0U || grid.cellAreasSquareMeters.size() != grid.totalCellCount || grid.edges.empty()) {
        return std::unexpected("Spherical Voronoi surface-flow graph requires non-empty cell areas and dual edges");
    }

    SurfaceFlowGraph graph{};
    graph.sphericalSubdivisionLevel = grid.subdivisionLevel;
    graph.cellAreasSquareMeters = grid.cellAreasSquareMeters;
    graph.edges.reserve(grid.edges.size());
    for (const auto& edge : grid.edges) {
        graph.edges.push_back(SurfaceFlowEdge{
            .firstCellIndex = edge.firstCellIndex,
            .secondCellIndex = edge.secondCellIndex,
            .edgeLengthMeters = edge.edgeLengthMeters,
            .centerDistanceMeters = edge.centerDistanceMeters,
        });
    }

    if (auto built = buildSurfaceFlowAdjacency(graph); !built) {
        return std::unexpected(std::move(built.error()));
    }
    return graph;
}

} // namespace derivean::simulation::surfaceFlow
