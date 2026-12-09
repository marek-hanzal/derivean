#include "free-surface-bending-inspector/service/FreeSurfaceBendingControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

FreeSurfaceBendingControls::~FreeSurfaceBendingControls() {
    if (loadButton_) loadButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (unloadButton_) unloadButton_->RemoveEventListener(Rml::EventId::Click, this);
}

bool FreeSurfaceBendingControls::attach(Rml::ElementDocument& document) {
    loadButton_ = document.GetElementById("load-free-surface-bending");
    unloadButton_ = document.GetElementById("unload-free-surface-bending");
    if (!loadButton_ || !unloadButton_) return false;
    loadButton_->AddEventListener(Rml::EventId::Click, this);
    unloadButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void FreeSurfaceBendingControls::ProcessEvent(Rml::Event& event) {
    action_ = event.GetCurrentElement() == loadButton_ ?
        FreeSurfaceBendingAction::ApplyWaveLoad : FreeSurfaceBendingAction::RemoveWaveLoad;
}

std::optional<FreeSurfaceBendingAction> FreeSurfaceBendingControls::takeAction() noexcept {
    return std::exchange(action_, std::nullopt);
}

} // namespace derivean::application::ui
