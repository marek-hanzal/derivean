#pragma once

#include <nlohmann/json.hpp>

#include <array>
#include <cstddef>

namespace derivean::simulation::planet {

template <std::size_t count>
[[nodiscard]] nlohmann::json describeNamedAmounts(const std::array<const char*, count>& names,
                                                  const std::array<double, count>& values) {
    auto readings = nlohmann::json::object();
    for (std::size_t index = 0; index < count; ++index) {
        readings[names[index]] = values[index];
    }
    return readings;
}

} // namespace derivean::simulation::planet
