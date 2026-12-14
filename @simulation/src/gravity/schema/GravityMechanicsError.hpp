#pragma once
#include <cstddef>
#include <optional>
#include <string>

namespace derivean::simulation::gravity {
struct GravityMechanicsError {
    std::string reason;
    // S01 source indices. A failed self interaction carries the same index twice.
    std::optional<std::size_t> point{};
    std::optional<std::size_t> otherPoint{};
};
} // namespace derivean::simulation::gravity
