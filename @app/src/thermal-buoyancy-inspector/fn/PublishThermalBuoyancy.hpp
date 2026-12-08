#pragma once

#include "thermal-buoyancy-inspector/schema/ThermalBuoyancyReference.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

[[nodiscard]] bool publishThermalBuoyancy(Rml::ElementDocument& document,
    const ThermalBuoyancyReference& reference, double sampleTemperatureKelvin);

} // namespace derivean::application::ui
