#pragma once

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

void initializePressureDrivenShearReadings(Rml::ElementDocument& document, double gravityMetersPerSecondSquared);
[[nodiscard]] bool publishPressureDrivenShear(Rml::ElementDocument& document, Rml::Element& specimen,
    double lengthMeters, double gravityMetersPerSecondSquared, double headMeters);

} // namespace derivean::application::ui
