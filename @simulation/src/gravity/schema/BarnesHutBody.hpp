#pragma once
#include "vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::simulation::gravity {
// Contiguous equivalent-sphere record laid out in Barnes-Hut leaf order for sequential cache access.
struct BarnesHutBody {
    core::Vector3Double centroidMeters{};
    double massKilograms{};
    double equivalentRadiusMeters{};
    std::uint32_t sourceIndex{};
};
} // namespace derivean::simulation::gravity
