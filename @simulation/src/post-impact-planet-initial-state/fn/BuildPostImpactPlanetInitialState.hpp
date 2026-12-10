#pragma once

#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"
#include "post-impact-planet-initial-state/schema/PostImpactPlanetInitialState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactPlanetInitialState> buildPostImpactPlanetInitialState(
    const PostImpactCoolingSetup& setup, const sphere::VoronoiSphereGrid& grid,
    std::optional<std::uint64_t> impactSeed);

} // namespace derivean::simulation::postImpact
