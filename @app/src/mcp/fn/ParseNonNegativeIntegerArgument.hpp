#pragma once

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdint>

namespace derivean::application {

inline bool parseNonNegativeIntegerArgument(const nlohmann::json& value, std::uint64_t maximumValue,
                                            std::uint64_t& parsedValueOut) {
    if (value.is_number_unsigned()) {
        const auto parsed = value.get<std::uint64_t>();
        if (parsed > maximumValue) {
            return false;
        }
        parsedValueOut = parsed;
        return true;
    }
    if (value.is_number_integer()) {
        const auto parsed = value.get<std::int64_t>();
        if (parsed < 0 || static_cast<std::uint64_t>(parsed) > maximumValue) {
            return false;
        }
        parsedValueOut = static_cast<std::uint64_t>(parsed);
        return true;
    }
    if (value.is_number_float()) {
        // JSON Schema "integer" accepts zero-fractional numbers such as 1.0 and 1e0.
        const double floatValue = value.get<double>();
        if (!std::isfinite(floatValue) || floatValue < 0.0 || std::trunc(floatValue) != floatValue ||
            floatValue > static_cast<double>(maximumValue)) {
            return false;
        }
        const auto converted = static_cast<std::uint64_t>(floatValue);
        if (converted > maximumValue || static_cast<double>(converted) != floatValue) {
            return false;
        }
        parsedValueOut = converted;
        return true;
    }
    return false;
}

} // namespace derivean::application
