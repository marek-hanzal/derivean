#pragma once

#include "atmosphere/schema/AtmosphereColumn.hpp"

namespace derivean::simulation::atmosphere {

// Standard state of each ideal gas at one bar. Mixture activities enter separately.
struct GasProperties {
    std::array<double, gasCount> enthalpyJoulesPerMole{};
    std::array<double, gasCount> gibbsOverGasConstantTemperature{};
};

} // namespace derivean::simulation::atmosphere
