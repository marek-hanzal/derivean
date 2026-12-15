#pragma once

#include "sphere-bvh/schema/SphereBvhNode.hpp"

#include <cstdint>
#include <vector>

namespace derivean::world::sphereBvh {

struct SphereBvh {
    std::vector<SphereBvhNode> nodes;
    std::vector<core::Vector3Double> columnBoundCentersMeters;
    std::vector<double> columnBoundRadiiMeters;
    std::uint32_t rootNodeIndex = 0U;
    double maximumRadiusMeters = 0.0;
};

} // namespace derivean::world::sphereBvh
