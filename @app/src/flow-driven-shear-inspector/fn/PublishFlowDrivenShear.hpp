#pragma once

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

void initializeFlowDrivenShearReadings(Rml::ElementDocument& document);
[[nodiscard]] bool publishFlowDrivenShear(Rml::ElementDocument& document, Rml::Element& specimen,
    double lengthMeters, double wallSpeedMetersPerSecond);

} // namespace derivean::application::ui
