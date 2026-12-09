#pragma once

#include "thermal-circulation/schema/ThermalCirculationHydraulics.hpp"
#include "thermal-circulation/schema/ThermalCirculationLoop.hpp"
#include "thermal-circulation/schema/ThermalCirculationReadings.hpp"

#include <optional>

namespace derivean::simulation::thermalCirculation {

// Evaluate the critically damped or overdamped continuation after the interfaces enter the vertical legs.
[[nodiscard]] std::optional<ThermalCirculationReadings> evaluateThermalCirculationThroughLegs(
    const ThermalCirculationLoop& loop, const ThermalCirculationHydraulics& hydraulics, double elapsedSeconds
) noexcept;

} // namespace derivean::simulation::thermalCirculation
