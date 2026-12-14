#pragma once
#include <cstddef>
#include <optional>
#include <string>

namespace derivean::simulation::motion {
struct MotionError {
    std::string reason;
    std::optional<std::size_t> point{};
    double elapsedSeconds = 0;
    std::optional<double> retrySeconds{};
};
} // namespace derivean::simulation::motion
