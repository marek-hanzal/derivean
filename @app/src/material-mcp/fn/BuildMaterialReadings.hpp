#pragma once

#include "chemistry/schema/ElementMasses.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <cstddef>

namespace derivean::application {

template <std::size_t count>
[[nodiscard]] nlohmann::json buildNamedMaterialReadings(const std::array<const char*, count>& names,
                                                        const std::array<double, count>& values) {
    auto readings = nlohmann::json::object();
    for (std::size_t index = 0; index < count; ++index) {
        readings[names[index]] = values[index];
    }
    return readings;
}

[[nodiscard]] inline nlohmann::json buildElementMassReadings(const simulation::chemistry::ElementMasses& elements) {
    return buildNamedMaterialReadings(simulation::chemistry::elementNames, elements);
}

} // namespace derivean::application
