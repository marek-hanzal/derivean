#include "planet-landing-controls/service/PlanetLandingControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

PlanetLandingControls::~PlanetLandingControls() {
    if (confirmLandingButton_) confirmLandingButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (probeEnterSurfaceButton_) probeEnterSurfaceButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (retryGenerationButton_) retryGenerationButton_->RemoveEventListener(Rml::EventId::Click, this);
}

bool PlanetLandingControls::attach(Rml::ElementDocument& document) {
    confirmLandingButton_ = document.GetElementById("confirm-landing-site");
    probeEnterSurfaceButton_ = document.GetElementById("probe-enter-surface");
    retryGenerationButton_ = document.GetElementById("retry-planet-generation");
    if (!confirmLandingButton_ || !probeEnterSurfaceButton_ || !retryGenerationButton_) return false;
    confirmLandingButton_->AddEventListener(Rml::EventId::Click, this);
    probeEnterSurfaceButton_->AddEventListener(Rml::EventId::Click, this);
    retryGenerationButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void PlanetLandingControls::ProcessEvent(Rml::Event& event) {
    if (event.GetCurrentElement() == retryGenerationButton_) {
        retryGenerationRequested_ = true;
    } else {
        landingConfirmationRequested_ = true;
    }
}

bool PlanetLandingControls::takeLandingConfirmationRequested() noexcept {
    return std::exchange(landingConfirmationRequested_, false);
}

bool PlanetLandingControls::takeRetryGenerationRequested() noexcept {
    return std::exchange(retryGenerationRequested_, false);
}

} // namespace derivean::application::ui
