#pragma once

#include "thermal-column-pair/schema/ThermalColumnPairReadings.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

[[nodiscard]] bool publishThermalColumnPair(Rml::ElementDocument& document,
    const simulation::thermalColumnPair::ThermalColumnPairReadings& readings, double referenceTemperatureKelvin);

} // namespace derivean::application::ui
