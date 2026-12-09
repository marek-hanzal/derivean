#pragma once

#include "thermal-circulation/schema/ThermalCirculationLoop.hpp"
#include "thermal-circulation/schema/ThermalCirculationReadings.hpp"

#include <optional>

namespace derivean::simulation::thermalCirculation {

// Positive flow rises in the left leg. Valid until either density interface leaves a horizontal return.
[[nodiscard]] std::optional<ThermalCirculationReadings> evaluateThermalCirculation(
    const ThermalCirculationLoop& loop, double elapsedSeconds
) noexcept;

} // namespace derivean::simulation::thermalCirculation
