#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include <vector>

namespace derivean::simulation::initialEquilibrium {
struct Trial {
    std::vector<world::MaterialPointInput> points;
    std::vector<double> pressurePascals;
    std::vector<double> bulkModulusPascals;
    std::vector<double> gravityNewtons;
    std::vector<double> forceNewtons;
    world::SpatialLayout layout{};
    double maximumAccelerationMetersPerSecondSquared{};
    double totalEnergyJoules{};
};
} // namespace derivean::simulation::initialEquilibrium
