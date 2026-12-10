#include "post-impact-melt-connection/fn/PostImpactMeltEdgeIndex.hpp"

#include "sphere/type/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::postImpact {

std::size_t postImpactMeltEdgeIndex(const sphere::VoronoiSphereGrid& grid) noexcept {
    const auto edge = std::ranges::min_element(grid.edges, {}, [&](const auto& candidate) {
        return std::abs(grid.cellDirections[candidate.firstCellIndex].coordinateY) +
               std::abs(grid.cellDirections[candidate.secondCellIndex].coordinateY);
    });
    return static_cast<std::size_t>(edge - grid.edges.begin());
}

} // namespace derivean::simulation::postImpact
