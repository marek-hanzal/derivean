#include "planet-surface-drop/service/SurfaceDropControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

SurfaceDropControls::~SurfaceDropControls() {
    if (runButton_) runButton_->RemoveEventListener(Rml::EventId::Click, this);
}

bool SurfaceDropControls::attach(Rml::ElementDocument& document) {
    runButton_ = document.GetElementById("release-surface-ledge");
    if (!runButton_) return false;
    runButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void SurfaceDropControls::ProcessEvent(Rml::Event&) {
    runRequested_ = true;
}

bool SurfaceDropControls::takeRunRequest() noexcept {
    return std::exchange(runRequested_, false);
}

} // namespace derivean::application::ui
