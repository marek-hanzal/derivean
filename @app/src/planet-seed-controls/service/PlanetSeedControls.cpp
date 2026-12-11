#include "planet-seed-controls/service/PlanetSeedControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

PlanetSeedControls::~PlanetSeedControls() {
    if (previous_) {
        previous_->RemoveEventListener(Rml::EventId::Click, this);
    }
    if (next_) {
        next_->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool PlanetSeedControls::attach(Rml::ElementDocument& document) {
    previous_ = document.GetElementById("previous-planet-seed");
    next_ = document.GetElementById("next-planet-seed");
    if (!previous_ || !next_) {
        return false;
    }
    previous_->AddEventListener(Rml::EventId::Click, this);
    next_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void PlanetSeedControls::ProcessEvent(Rml::Event& event) {
    pendingStep_ = event.GetCurrentElement() == previous_ ? PlanetSeedStep::Previous : PlanetSeedStep::Next;
}

std::optional<PlanetSeedStep> PlanetSeedControls::takeStep() noexcept {
    return std::exchange(pendingStep_, std::nullopt);
}

} // namespace derivean::application::ui
