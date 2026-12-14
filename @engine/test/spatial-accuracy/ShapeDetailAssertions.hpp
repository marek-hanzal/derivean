#pragma once

#include <cmath>
#include <expected>
#include <format>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace derivean::engine::test::spatialAccuracy {
inline void requireShapeCondition(bool condition, std::string_view description) {
    if (!condition) {
        throw std::runtime_error(std::string(description));
    }
}

inline void requireShapeBetween(double value, double lower, double upper, std::string_view description,
                                std::string_view unit) {
    if (!(lower <= value && value <= upper)) {
        throw std::runtime_error(std::format("{}: {:.17g} {}; expected [{:.17g}, {:.17g}] {}", description, value, unit,
                                             lower, upper, unit));
    }
}

inline void requireShapeNear(double value, double expected, double tolerance, std::string_view description,
                             std::string_view unit) {
    if (!(std::abs(value - expected) <= tolerance)) {
        throw std::runtime_error(std::format("{}: {:.17g} {}; expected {:.17g} ± {:.3g} {}", description, value, unit,
                                             expected, tolerance, unit));
    }
}

template <typename Value> Value shapeReading(std::expected<Value, std::string> result, std::string_view description) {
    if (!result) {
        throw std::runtime_error(std::format("{}: {}", description, result.error()));
    }
    return std::move(*result);
}
} // namespace derivean::engine::test::spatialAccuracy
