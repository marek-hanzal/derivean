#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::settlingEnthalpy {
struct CoupledSettlingState;
}

namespace derivean::application::ui {

void applyCoupledSettlingReadings(Rml::ElementDocument& document,
    const simulation::settlingEnthalpy::CoupledSettlingState& state);

} // namespace derivean::application::ui
