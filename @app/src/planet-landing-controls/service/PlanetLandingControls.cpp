#include "planet-landing-controls/service/PlanetLandingControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

PlanetLandingControls::~PlanetLandingControls() {
    if (continueGenerationButton_) {
        continueGenerationButton_->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool PlanetLandingControls::attach(Rml::ElementDocument& document) {
    continueGenerationButton_ = document.GetElementById("continue-planet-generation");
    if (!continueGenerationButton_) {
        return false;
    }
    continueGenerationButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void PlanetLandingControls::ProcessEvent(Rml::Event& event) {
    if (event.GetCurrentElement() == continueGenerationButton_) {
        continueGenerationRequested_ = true;
    }
}

bool PlanetLandingControls::takeContinueGenerationRequested() noexcept {
    return std::exchange(continueGenerationRequested_, false);
}

} // namespace derivean::application::ui
