#pragma once

#include "thermal-column-pair/schema/ThermalColumnPairConfiguration.hpp"
#include "thermal-column-pair/schema/ThermalColumnPairReadings.hpp"

#include <optional>

namespace derivean::simulation::thermalColumnPair {

// Two adjacent columns of two equal cubes. The shared faces conduct and the top
// boundaries radiate. The remaining outside faces are insulated.
[[nodiscard]] std::optional<ThermalColumnPairReadings> evaluateThermalColumnPair(
    const ThermalColumnPairConfiguration& configuration, double elapsedSeconds) noexcept;

} // namespace derivean::simulation::thermalColumnPair
