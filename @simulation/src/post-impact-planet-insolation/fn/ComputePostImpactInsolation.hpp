#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <array>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::array<double, postImpactPlanetRegionCount> computePostImpactInsolation(
    const sphere::VoronoiSphereGrid& grid) noexcept;

} // namespace derivean::simulation::postImpact
