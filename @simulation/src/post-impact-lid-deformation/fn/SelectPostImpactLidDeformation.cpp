#include "post-impact-lid-deformation/fn/SelectPostImpactLidDeformation.hpp"

#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>

namespace derivean::simulation::postImpact {

std::optional<PostImpactLidDeformation> selectPostImpactLidDeformation(std::span<const double> insolation,
                                                                       std::span<const double> initialTemperature) {
    const auto& grid = postImpactPlanetGrid();
    const auto& edges = grid.edges;
    const auto forcingContrast = [&](const auto& edge) {
        return std::pair{std::abs(insolation[edge.secondCellIndex] - insolation[edge.firstCellIndex]),
                         std::abs(initialTemperature[edge.secondCellIndex] - initialTemperature[edge.firstCellIndex])};
    };
    const auto primary = std::ranges::max_element(edges, {}, forcingContrast);
    if (primary == edges.end() || forcingContrast(*primary) == std::pair{0.0, 0.0}) {
        return std::nullopt;
    }

    auto neighbor = edges.end();
    std::size_t sharedRegion = 0;
    const auto coordinates = [](const auto& direction) {
        return std::tie(direction.coordinateX, direction.coordinateY, direction.coordinateZ);
    };
    for (auto edge = edges.begin(); edge != edges.end(); ++edge) {
        if (edge == primary) {
            continue;
        }
        // A shared corner is copied from the same Delaunay circumcenter into both edges.
        const auto beginsAt = coordinates(edge->voronoiStartDirection);
        const auto endsAt = coordinates(edge->voronoiEndDirection);
        const auto primaryStart = coordinates(primary->voronoiStartDirection);
        const auto primaryEnd = coordinates(primary->voronoiEndDirection);
        if (beginsAt != primaryStart && beginsAt != primaryEnd && endsAt != primaryStart && endsAt != primaryEnd) {
            continue;
        }
        const auto touches = [&](std::size_t region) {
            return edge->firstCellIndex == region || edge->secondCellIndex == region;
        };
        const bool sharesFirst = touches(primary->firstCellIndex);
        if (!sharesFirst && !touches(primary->secondCellIndex)) {
            continue;
        }
        if (neighbor != edges.end() && forcingContrast(*edge) <= forcingContrast(*neighbor)) {
            continue;
        }
        neighbor = edge;
        sharedRegion = sharesFirst ? primary->firstCellIndex : primary->secondCellIndex;
    }
    if (neighbor == edges.end()) {
        return std::nullopt;
    }
    PostImpactLidDeformation result{};
    result.edgeIndices[0] = static_cast<std::size_t>(primary - edges.begin());
    result.edgeIndices[1] = static_cast<std::size_t>(neighbor - edges.begin());
    result.contactCount = 2;
    result.sharedRegionIndex = sharedRegion;
    const auto sideCount = grid.cellPolygonVertexCounts[sharedRegion];
    if (sideCount > result.edgeIndices.size()) {
        return std::nullopt;
    }
    for (std::size_t side = 0; side < sideCount; ++side) {
        const auto edgeIndex = grid.cellIncidentEdgeIndices[sharedRegion][side];
        if (edgeIndex == result.edgeIndices[0] || edgeIndex == result.edgeIndices[1]) {
            continue;
        }
        result.edgeIndices[result.contactCount++] = edgeIndex;
    }
    for (std::size_t index = 0; index < result.contactCount; ++index) {
        const auto& edge = edges[result.edgeIndices[index]];
        const auto outerRegion = edge.firstCellIndex == sharedRegion ? edge.secondCellIndex : edge.firstCellIndex;
        result.surroundingAreaSquareMeters += grid.cellAreasSquareMeters[outerRegion];
    }
    return result;
}

} // namespace derivean::simulation::postImpact
