#include "post-impact-origin-inspector/service/ImpactSeedControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

ImpactSeedControls::~ImpactSeedControls() {
    if (previous_) {
        previous_->RemoveEventListener(Rml::EventId::Click, this);
    }
    if (next_) {
        next_->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool ImpactSeedControls::attach(Rml::ElementDocument& document) {
    previous_ = document.GetElementById("previous-impact-seed");
    next_ = document.GetElementById("next-impact-seed");
    if (!previous_ || !next_) {
        return false;
    }
    previous_->AddEventListener(Rml::EventId::Click, this);
    next_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void ImpactSeedControls::ProcessEvent(Rml::Event& event) {
    pendingStep_ = event.GetCurrentElement() == previous_ ? ImpactSeedStep::Previous : ImpactSeedStep::Next;
}

std::optional<ImpactSeedStep> ImpactSeedControls::takeStep() noexcept {
    return std::exchange(pendingStep_, std::nullopt);
}

} // namespace derivean::application::ui
