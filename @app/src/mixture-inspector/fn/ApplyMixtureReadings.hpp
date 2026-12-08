#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::mixtureCooling {
struct MixtureCoolingState;
}

namespace derivean::application::ui {

void applyMixtureReadings(Rml::ElementDocument& document, const simulation::mixtureCooling::MixtureCoolingState& state);

} // namespace derivean::application::ui
