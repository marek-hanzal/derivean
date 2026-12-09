#include "planet-surface-heating/service/SurfaceHeatingControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

using simulation::postImpact::MantleConvection;

SurfaceHeatingControls::~SurfaceHeatingControls() {
    if (sameSupply_) sameSupply_->RemoveEventListener(Rml::EventId::Click, this);
    if (centerConduction_) centerConduction_->RemoveEventListener(Rml::EventId::Click, this);
}

bool SurfaceHeatingControls::attach(Rml::ElementDocument& document) {
    sameSupply_ = document.GetElementById("surface-same-supply");
    centerConduction_ = document.GetElementById("surface-center-conduction");
    if (!sameSupply_ || !centerConduction_) return false;
    sameSupply_->AddEventListener(Rml::EventId::Click, this);
    centerConduction_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void SurfaceHeatingControls::ProcessEvent(Rml::Event& event) {
    selection_ = event.GetCurrentElement() == sameSupply_ ? MantleConvection::Enabled : MantleConvection::Disabled;
}

std::optional<MantleConvection> SurfaceHeatingControls::takeSelection() noexcept {
    return std::exchange(selection_, std::nullopt);
}

} // namespace derivean::application::ui
