#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::settlingInterface {
struct SettlingInterfaceCoolingState;
}

namespace derivean::application::ui {

void applySettlingInterfaceReadings(Rml::ElementDocument& document,
    const simulation::settlingInterface::SettlingInterfaceCoolingState& state);

} // namespace derivean::application::ui
