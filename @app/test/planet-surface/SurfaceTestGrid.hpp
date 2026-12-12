#pragma once

#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <array>

namespace derivean::application::test {

[[nodiscard]] inline auto buildSurfaceTestGrid(double radiusMeters) {
    const std::array radii{0.5 * radiusMeters, radiusMeters, 1.01 * radiusMeters};
    return world::buildWorldGrid(world::standardPanelWidth, radii, radiusMeters);
}

struct PanelSeam {
    std::uint32_t firstCellIndex;
    std::uint32_t secondCellIndex;
    world::Vector3Double startDirection;
    world::Vector3Double endDirection;
};

// The right edge of panel zero crosses into the neighboring panel.
[[nodiscard]] inline PanelSeam panelSeam(const world::WorldGrid& grid) {
    const auto first = (grid.panelWidth / 2 + 1) * grid.panelWidth - 1;
    const auto& corners = grid.cellPolygonCornerDirections[first];
    return {first, world::surfaceNeighbors(grid, first)[1], corners[1], corners[2]};
}

} // namespace derivean::application::test
