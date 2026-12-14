#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::world {
struct MatterRefinementLimits {
    std::size_t maximumResultPoints = std::numeric_limits<std::uint32_t>::max();
    double relativeTolerance = 1e-10;
    Vector3Double angularMomentumOriginMeters{};
    // Positive finite scales along the planet axes. Equal scales preserve Euclidean edge order.
    Vector3Double resolutionMeters{1, 1, 1};
};
} // namespace derivean::world
