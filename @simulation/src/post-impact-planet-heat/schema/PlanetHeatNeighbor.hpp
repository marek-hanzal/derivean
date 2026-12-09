#pragma once

#include <cstddef>

namespace derivean::simulation::postImpact {

struct PlanetHeatNeighbor {
    std::size_t region;
    double lengthToDistanceRatio;
};

} // namespace derivean::simulation::postImpact
