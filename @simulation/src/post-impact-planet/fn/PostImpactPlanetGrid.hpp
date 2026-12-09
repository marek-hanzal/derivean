#pragma once

#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstddef>

namespace derivean::simulation::postImpact {

[[nodiscard]] const sphere::VoronoiSphereGrid& postImpactPlanetGrid();
[[nodiscard]] std::size_t locatePostImpactPlanetRegion(math::Vector3Double direction);

} // namespace derivean::simulation::postImpact
