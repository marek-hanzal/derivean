#include "planet-covered-melt-inspector/service/PlanetCoveredMeltControls.hpp"

#include "post-impact-covered-melt/constant/PostImpactCoveredMeltLimits.hpp"
#include "post-impact-covered-melt/fn/ControlPostImpactCoveredMeltFlow.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Event.h>
#include <format>

namespace derivean::application::ui {
namespace {

constexpr std::array buttonIdentifiers{"covered-melt-equal", "covered-melt-load", "covered-melt-advance", "covered-melt-apply"};

} // namespace

PlanetCoveredMeltControls::PlanetCoveredMeltControls(Rml::ElementDocument& document,
    std::optional<simulation::postImpact::PostImpactCoveredMeltFlow>& flow) : document_(document), flow_(flow) {}

PlanetCoveredMeltControls::~PlanetCoveredMeltControls() {
    for (auto* button : buttons_) {
        if (button) button->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool PlanetCoveredMeltControls::attach() {
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        auto* button = document_.GetElementById(buttonIdentifiers[index]);
        if (!button) return false;
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }
    publish();
    return true;
}

void PlanetCoveredMeltControls::setLayer(std::optional<simulation::postImpact::PostImpactCoveredMeltLayer> layer,
    std::optional<simulation::postImpact::PostImpactMeltCoolingReading> cooling) {
    layer_ = layer;
    cooling_ = cooling;
    flow_.reset();
    publish();
}

void PlanetCoveredMeltControls::setApply(std::function<const char*()> apply) {
    apply_ = std::move(apply);
    publish();
}

bool PlanetCoveredMeltControls::reset(double preparedFirstCellMassFraction) {
    if (!layer_) return false;
    const auto flow = simulation::postImpact::startPostImpactCoveredMeltFlow(*layer_, preparedFirstCellMassFraction);
    if (!flow) return false;
    flow_ = flow;
    publish();
    return true;
}

bool PlanetCoveredMeltControls::advance(double seconds) {
    if (!flow_ || !simulation::postImpact::advancePostImpactCoveredMeltFlow(*flow_, seconds)) return false;
    publish();
    return true;
}

void PlanetCoveredMeltControls::publish() {
    const auto setEnabled = [](Rml::Element& button, bool enabled) {
        if (enabled) button.RemoveAttribute("disabled");
        else button.SetAttribute("disabled", "");
    };
    setEnabled(*buttons_[0], layer_.has_value());
    setEnabled(*buttons_[1], layer_.has_value());
    setEnabled(*buttons_[2], flow_ && flow_->accepted.elapsedSeconds < flow_->durationSeconds);
    setEnabled(*buttons_[3], apply_ && flow_ && flow_->preparedFirstCellMassFraction != 0.0 &&
        flow_->layer.referencePressureDifferencePascals == 0.0);

    if (cooling_) {
        const auto status = std::format("{} · {} → {}", cooling_->complete ? "Applied to planetary cooling" : "Release in progress",
            cooling_->regions[0], cooling_->regions[1]);
        setDocumentElementText(document_, "covered-melt-layer", status.c_str());
        setDocumentElementText(document_, "covered-melt-pressure", cooling_->complete ? "0 Pa at release end" : "—");
        setDocumentElementNumber(document_, "covered-melt-mass", "%+.4g kg", cooling_->netMassTowardSecondKilograms);
        setDocumentElementNumber(document_, "covered-melt-enthalpy", "%+.4g J", cooling_->netEnthalpyTowardSecondJoules);
        return;
    }
    const auto site = layer_ ? std::format("{} → {} · {:.2f}–{:.2f} km", layer_->regions[0], layer_->regions[1],
        layer_->shallowDepthMeters / 1000.0, layer_->deepDepthMeters / 1000.0) : "No eligible liquid layer under solid cover";
    setDocumentElementText(document_, "covered-melt-layer", site.c_str());
    if (!flow_) {
        setDocumentElementText(document_, "covered-melt-pressure", "—");
        setDocumentElementText(document_, "covered-melt-mass", "—");
        setDocumentElementText(document_, "covered-melt-enthalpy", "—");
        return;
    }
    const auto& reading = flow_->accepted;
    setDocumentElementNumber(document_, "covered-melt-pressure", "%+.4g Pa", reading.pressureDifferencePascals);
    setDocumentElementNumber(document_, "covered-melt-mass", "%+.4g kg", reading.transferredMassKilograms);
    setDocumentElementNumber(document_, "covered-melt-enthalpy", "%+.4g J", reading.transferredEnthalpyJoules);
}

void PlanetCoveredMeltControls::ProcessEvent(Rml::Event& event) {
    const auto& identifier = event.GetCurrentElement()->GetId();
    if (identifier == buttonIdentifiers[3]) {
        if (apply_) {
            const char* error = apply_();
            setDocumentElementText(document_, "covered-melt-layer", error ? error : "Applying release to planet…");
        }
        return;
    }
    const bool accepted = identifier == buttonIdentifiers[2] ? flow_ && advance(flow_->durationSeconds / 4.0) :
        reset(identifier == buttonIdentifiers[1] ? simulation::postImpact::coveredMeltControlMassFraction : 0.0);
    if (!accepted) setDocumentElementText(document_, "covered-melt-layer", "Could not advance this release");
}

bool DiagnosticHud::initializePlanetCoveredMeltControls(std::optional<simulation::postImpact::PostImpactCoveredMeltFlow>& flow) {
    if (!document_) return false;
    auto controls = std::make_unique<PlanetCoveredMeltControls>(*document_, flow);
    if (!controls->attach()) return false;
    planetCoveredMeltControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
