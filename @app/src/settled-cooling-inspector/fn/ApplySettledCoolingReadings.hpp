#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::mixtureRadialCooling {
struct MixtureRadialCoolingState;
}

namespace derivean::application::ui {

void applySettledCoolingReadings(Rml::ElementDocument& document,
    const simulation::mixtureRadialCooling::MixtureRadialCoolingState& cooling);

} // namespace derivean::application::ui
