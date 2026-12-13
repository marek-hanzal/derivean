#pragma once
#include "atmosphere/schema/InitialAtmosphere.hpp"

namespace derivean::simulation::atmosphere {
[[nodiscard]] inline double massFromRockKilograms(const InitialAtmosphere& gas) noexcept {
    double total = 0.;
    for (const auto& column : gas.columns) {
        total += column.massFromRockKilograms;
    }
    return total;
}

[[nodiscard]] inline double energyFromRockJoules(const InitialAtmosphere& gas) noexcept {
    double total = 0.;
    for (const auto& column : gas.columns) {
        total += column.energyFromRockJoules;
    }
    return total;
}
} // namespace derivean::simulation::atmosphere
