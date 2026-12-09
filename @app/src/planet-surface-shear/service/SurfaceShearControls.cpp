#include "planet-surface-shear/service/SurfaceShearControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

SurfaceShearControls::~SurfaceShearControls() {
    if (runButton_) runButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (loadBondButton_) loadBondButton_->RemoveEventListener(Rml::EventId::Click, this);
}

bool SurfaceShearControls::attach(Rml::ElementDocument& document) {
    runButton_ = document.GetElementById("run-surface-shear");
    loadBondButton_ = document.GetElementById("load-surface-shear-bond");
    if (!runButton_ || !loadBondButton_) return false;
    runButton_->AddEventListener(Rml::EventId::Click, this);
    loadBondButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void SurfaceShearControls::ProcessEvent(Rml::Event& event) {
    runRequested_ = event.GetCurrentElement() == loadBondButton_ ? SurfaceShearRun::LoadToFailure : SurfaceShearRun::Flow;
}

std::optional<SurfaceShearRun> SurfaceShearControls::takeRunRequest() noexcept {
    return std::exchange(runRequested_, std::nullopt);
}

} // namespace derivean::application::ui
