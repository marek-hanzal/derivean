#pragma once

#include "thermal-circulation/schema/ThermalCirculationLoop.hpp"
#include "thermal-circulation/schema/ThermalCirculationReadings.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

[[nodiscard]] bool publishThermalCirculation(Rml::ElementDocument& document,
    const simulation::thermalCirculation::ThermalCirculationLoop& loop,
    const simulation::thermalCirculation::ThermalCirculationReadings& readings,
    double leftTemperatureKelvin, double rightTemperatureKelvin);

} // namespace derivean::application::ui
