#pragma once
#include "matter-range/schema/RangeQuantity.hpp"
#include <cstdint>
#include <limits>
#include <optional>

namespace derivean::world {
struct RangeRequest {
    RangeQuantity quantity = RangeQuantity::density;
    std::uint32_t component = 0;
    double maximumAbsoluteEndpointError = std::numeric_limits<double>::infinity();
    std::optional<double> strictThreshold;
};
} // namespace derivean::world
