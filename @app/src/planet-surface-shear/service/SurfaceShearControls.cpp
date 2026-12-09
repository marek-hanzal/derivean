#include "planet-surface-shear/service/SurfaceShearControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

SurfaceShearControls::~SurfaceShearControls() {
    if (runButton_) runButton_->RemoveEventListener(Rml::EventId::Click, this);
}

bool SurfaceShearControls::attach(Rml::ElementDocument& document) {
    runButton_ = document.GetElementById("run-surface-shear");
    if (!runButton_) return false;
    runButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void SurfaceShearControls::ProcessEvent(Rml::Event&) {
    runRequested_ = true;
}

bool SurfaceShearControls::takeRunRequest() noexcept {
    return std::exchange(runRequested_, false);
}

} // namespace derivean::application::ui
