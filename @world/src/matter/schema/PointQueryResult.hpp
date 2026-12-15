#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::world {

struct PointQueryResult {
    bool occupied = false;
    std::uint32_t cellIndex = 0U;
    std::uint32_t columnIndex = centralCoreColumnSentinel;
    std::uint32_t layerIndex = 0U;
    double radiusMeters = 0.0;
    double surfaceRadiusMeters = 0.0;
    double depthBelowSurfaceMeters = 0.0;
    double signedHeightMeters = 0.0;
    core::Vector3Double unitDirection{1.0, 0.0, 0.0};
};

} // namespace derivean::world
