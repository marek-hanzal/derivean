#pragma once

#include "thermal-buoyancy-inspector/schema/ThermalBuoyancyReference.hpp"
#include "thermal-circulation/schema/ThermalCirculationLoop.hpp"

#include <optional>

namespace derivean::application::ui {

[[nodiscard]] std::optional<simulation::thermalCirculation::ThermalCirculationLoop> makeThermalCirculationLoop(
    const ThermalBuoyancyReference& reference, double leftTemperatureKelvin, double rightTemperatureKelvin) noexcept;

} // namespace derivean::application::ui
