#pragma once

#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/schema/RegionalLidDeformation.hpp"

#include <glm/geometric.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline std::optional<RegionalLidDeformation> buildRegionalLidDeformation(
    const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling) {
    using namespace ::derivean::simulation::postImpact;
    if (!cooling.lidDeformation) return std::nullopt;
    const auto& deformation = *cooling.lidDeformation;
    const auto& grid = postImpactPlanetGrid();
    const auto& edge = grid.edges[deformation.edgeIndex];
    const auto vector = [](auto direction) {
        return glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    };
    const auto up = glm::normalize(vector(edge.voronoiStartDirection) + vector(edge.voronoiEndDirection));
    const auto across = vector(grid.cellDirections[edge.secondCellIndex]) - vector(grid.cellDirections[edge.firstCellIndex]);
    const auto east = glm::normalize(across - glm::dot(across, up) * up);
    const double correction = deformation.sharedSolidDepthMeters > 0.0 ?
        0.5 * (deformation.freeVerticalOffsetMeters - deformation.contact.bands.front().slipMeters) : 0.0;
    return RegionalLidDeformation{east, up, glm::cross(east, up), edge.firstCellIndex, edge.secondCellIndex, correction};
}

} // namespace derivean::engine::surfaceExplorer
