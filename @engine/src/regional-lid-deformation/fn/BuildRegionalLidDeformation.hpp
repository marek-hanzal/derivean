#pragma once

#include "post-impact-lid-deformation/schema/PostImpactLidDeformation.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-lid-deformation/schema/RegionalLidDeformation.hpp"

#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline RegionalLidDeformation buildRegionalLidDeformation(
    const ::derivean::simulation::postImpact::PostImpactLidDeformation& lid, std::size_t contactIndex,
    bool hasTranslatedLid) {
    using namespace ::derivean::simulation::postImpact;
    const auto& contact = lid.shear.contacts[contactIndex];
    const auto& grid = postImpactPlanetGrid();
    const auto& edge = grid.edges[lid.edgeIndices[contactIndex]];
    const auto vector = [](auto direction) {
        return glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    };
    const auto up = glm::normalize(vector(edge.voronoiStartDirection) + vector(edge.voronoiEndDirection));
    const auto across =
        vector(grid.cellDirections[edge.secondCellIndex]) - vector(grid.cellDirections[edge.firstCellIndex]);
    const auto east = glm::normalize(across - glm::dot(across, up) * up);
    const double correction = !hasTranslatedLid && contact.loading.sharedSolidDepthMeters > 0.0
                                  ? 0.5 * (contact.loading.imposedOffsetMeters - contact.bands.front().slipMeters)
                                  : 0.0;
    return RegionalLidDeformation{east,      up, glm::cross(east, up), edge.firstCellIndex, edge.secondCellIndex,
                                  correction};
}

} // namespace derivean::engine::surfaceExplorer
