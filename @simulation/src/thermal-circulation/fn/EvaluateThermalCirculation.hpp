#pragma once

#include "thermal-circulation/schema/ThermalCirculationLoop.hpp"
#include "thermal-circulation/schema/ThermalCirculationReadings.hpp"

#include <optional>

namespace derivean::simulation::thermalCirculation {

// Positive flow rises in the left leg. After startup, supports overdamped flow toward stable stratification.
[[nodiscard]] std::optional<ThermalCirculationReadings> evaluateThermalCirculation(
    const ThermalCirculationLoop& loop, double elapsedSeconds
) noexcept;

} // namespace derivean::simulation::thermalCirculation
