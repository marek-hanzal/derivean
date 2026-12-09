#pragma once

#include <cstddef>

namespace derivean::simulation::sphere {
struct VoronoiSphereGrid;
}

namespace derivean::simulation::postImpact {

// Returns edges.size() for an empty grid. Grid order breaks ties.
[[nodiscard]] std::size_t postImpactMeltEdgeIndex(const sphere::VoronoiSphereGrid& grid) noexcept;

} // namespace derivean::simulation::postImpact
