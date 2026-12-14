#pragma once
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace derivean::simulation::test::motionReference {
inline void compare(const char* quantity, double actual, double expected, double allowance, const char* unit) {
    if (!std::isfinite(actual) || !std::isfinite(expected) || !std::isfinite(allowance) ||
        std::abs(actual - expected) > allowance) {
        char message[512];
        std::snprintf(message, sizeof(message), "%s measured %.17g expected %.17g within %.9g %s", quantity, actual,
                      expected, allowance, unit);
        throw std::runtime_error(message);
    }
}
} // namespace derivean::simulation::test::motionReference
