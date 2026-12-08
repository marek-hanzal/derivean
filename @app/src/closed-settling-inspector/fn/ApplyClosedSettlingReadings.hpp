#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::settlingEnthalpy {
struct SettlingRegion;
}

namespace derivean::application::ui {

void applyClosedSettlingReadings(Rml::ElementDocument& document, const simulation::settlingEnthalpy::SettlingRegion& region);

} // namespace derivean::application::ui
