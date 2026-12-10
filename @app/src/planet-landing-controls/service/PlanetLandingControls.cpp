#include "planet-landing-controls/service/PlanetLandingControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

PlanetLandingControls::~PlanetLandingControls() {
    if (retryGenerationButton_) {
        retryGenerationButton_->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool PlanetLandingControls::attach(Rml::ElementDocument& document) {
    retryGenerationButton_ = document.GetElementById("retry-planet-generation");
    if (!retryGenerationButton_) {
        return false;
    }
    retryGenerationButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void PlanetLandingControls::ProcessEvent(Rml::Event& event) {
    if (event.GetCurrentElement() == retryGenerationButton_) {
        retryGenerationRequested_ = true;
    }
}

bool PlanetLandingControls::takeRetryGenerationRequested() noexcept {
    return std::exchange(retryGenerationRequested_, false);
}

} // namespace derivean::application::ui
