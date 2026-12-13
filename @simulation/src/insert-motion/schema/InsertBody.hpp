#pragma once
#include "insert-motion/schema/InsertContact.hpp"
#include "world-cut/schema/CarriedCut.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include <optional>
#include <vector>

namespace derivean::simulation::magma::inserts {
struct InsertBody {
    world::MetricCube cube;
    std::optional<world::CarriedCut> cut;
    std::vector<InsertContact> contacts{};
    double faceSpeedMetersPerSecond{};
};
} // namespace derivean::simulation::magma::inserts
