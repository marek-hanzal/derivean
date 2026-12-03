#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <vector>

namespace derivean::mantle {

struct MantleSample {
    double temp{};            // K anomaly
    geometry::Vec3 velocity;  // m/yr ECEF tangent vector
    double divergence{};      // 1/yr
};

struct MantleInterpolation {
    std::array<int, 4> nodes{};
    double longitude{};
    double latitude{};
};

// Precomputed per-node ECEF velocity and polar-ring averages for O(1) cell sampling on the crust grid.
struct MantleSampleCache {
    std::vector<geometry::Vec3> velEcef;
    double northTemp{}, southTemp{};
    double northDiv{}, southDiv{};
    geometry::Vec3 northVel{}, southVel{};
};

} // namespace derivean::mantle
