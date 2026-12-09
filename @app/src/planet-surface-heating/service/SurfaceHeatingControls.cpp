#include "planet-surface-heating/service/SurfaceHeatingControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

using simulation::postImpact::MantleConvection;

SurfaceHeatingControls::~SurfaceHeatingControls() {
    if (sameSupply_) sameSupply_->RemoveEventListener(Rml::EventId::Click, this);
    if (eastConduction_) eastConduction_->RemoveEventListener(Rml::EventId::Click, this);
}

bool SurfaceHeatingControls::attach(Rml::ElementDocument& document) {
    sameSupply_ = document.GetElementById("surface-same-supply");
    eastConduction_ = document.GetElementById("surface-east-conduction");
    if (!sameSupply_ || !eastConduction_) return false;
    sameSupply_->AddEventListener(Rml::EventId::Click, this);
    eastConduction_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void SurfaceHeatingControls::ProcessEvent(Rml::Event& event) {
    selection_ = event.GetCurrentElement() == sameSupply_ ? MantleConvection::Enabled : MantleConvection::Disabled;
}

std::optional<MantleConvection> SurfaceHeatingControls::takeSelection() noexcept {
    return std::exchange(selection_, std::nullopt);
}

} // namespace derivean::application::ui
