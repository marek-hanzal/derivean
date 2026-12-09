#pragma once

#include "post-impact-planet-heat/schema/PlanetHeatNeighbor.hpp"
#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"

#include <array>
#include <vector>

namespace derivean::simulation::postImpact {

struct PlanetHeatAdjacency {
    std::array<std::vector<PlanetHeatNeighbor>, postImpactPlanetRegionCount> neighbors;
    std::array<double, postImpactPlanetRegionCount> ratioSums{};
    std::vector<double> mantleShellConductancePerRatio;
};

} // namespace derivean::simulation::postImpact
