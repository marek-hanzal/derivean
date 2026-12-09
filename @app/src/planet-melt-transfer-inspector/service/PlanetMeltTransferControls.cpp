#include "planet-melt-transfer-inspector/service/PlanetMeltTransferControls.hpp"

#include "free-surface-inspector/fn/PublishStripProfile.hpp"
#include "post-impact-melt-transfer/fn/ControlPostImpactMeltTransferTrial.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Event.h>
#include <cmath>
#include <format>

namespace derivean::application::ui {
namespace {

constexpr char equalIdentifier[] = "melt-transfer-equal";
constexpr char raisedIdentifier[] = "melt-transfer-raised";
constexpr char advanceIdentifier[] = "melt-transfer-advance";

} // namespace

PlanetMeltTransferControls::PlanetMeltTransferControls(
    Rml::ElementDocument& document, simulation::postImpact::PostImpactMeltTransferTrial& trial)
    : document_(document), trial_(trial) {}

PlanetMeltTransferControls::~PlanetMeltTransferControls() {
    for (auto* button : buttons_) {
        if (button) button->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool PlanetMeltTransferControls::attach() {
    constexpr std::array identifiers{equalIdentifier, raisedIdentifier, advanceIdentifier};
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (!button) return false;
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }
    setDocumentElementText(document_, "melt-transfer-regions",
        std::format("{} / {}", trial_.geometry.regions[0], trial_.geometry.regions[1]).c_str());
    return reset(false);
}

bool PlanetMeltTransferControls::reset(bool raised) {
    if (!simulation::postImpact::resetPostImpactMeltTransferTrial(trial_, raised)) return false;
    publish();
    return true;
}

bool PlanetMeltTransferControls::advance(double seconds) {
    if (!simulation::postImpact::advancePostImpactMeltTransferTrial(trial_, seconds)) return false;
    publish();
    return true;
}

void PlanetMeltTransferControls::publish() {
    const auto& readings = trial_.accepted;
    buttons_[0]->SetClass("is-active", !trial_.raised);
    buttons_[1]->SetClass("is-active", trial_.raised);
    if (readings.elapsedSeconds == readings.periodSeconds) buttons_[2]->SetAttribute("disabled", "");
    else buttons_[2]->RemoveAttribute("disabled");

    constexpr double secondsPerHour = 3600.0;
    constexpr double halfDisplayIncrementMeters = 0.005;
    const auto visibleOffset = [](double meters) { return std::abs(meters) < halfDisplayIncrementMeters ? 0.0 : meters; };
    const double profileScale = trial_.geometry.referenceDepthMeters *
        simulation::postImpact::postImpactMeltTrialRelativeHeadDifference;
    publishStripProfile(document_, "melt-transfer-profile", readings.surfaceOffsetsMeters, profileScale);
    setDocumentElementText(document_, "melt-transfer-clock",
        std::format("{:.2f} / {:.2f} h", readings.elapsedSeconds / secondsPerHour,
            readings.periodSeconds / secondsPerHour).c_str());
    setDocumentElementText(document_, "melt-transfer-levels",
        std::format("{:+.2f} / {:+.2f} m", visibleOffset(readings.surfaceOffsetsMeters[0]),
            visibleOffset(readings.surfaceOffsetsMeters[1])).c_str());
    setDocumentElementNumber(document_, "melt-transfer-pressure", "%+.2f MPa", readings.pressureDropPascals / 1'000'000.0);
    setDocumentElementNumber(document_, "melt-transfer-speed", "%+.3f m/s", readings.faceVelocityMetersPerSecond);
    setDocumentElementNumber(document_, "melt-transfer-mass", "%+.3e kg", readings.transferredMassKilograms);
    const double initialEnergy = readings.initialGravitationalEnergyJoules;
    const double relativeEnergyDrift = initialEnergy > 0.0 ?
        (readings.gravitationalEnergyJoules + readings.kineticEnergyJoules - initialEnergy) / initialEnergy : 0.0;
    setDocumentElementNumber(document_, "melt-transfer-energy-drift", "%+.2e", relativeEnergyDrift);
    setDocumentElementText(document_, "melt-transfer-status", "");
}

void PlanetMeltTransferControls::ProcessEvent(Rml::Event& event) {
    const auto& identifier = event.GetCurrentElement()->GetId();
    const bool accepted = identifier == advanceIdentifier ? advance(trial_.accepted.periodSeconds / 4.0) :
        reset(identifier == raisedIdentifier);
    if (!accepted) setDocumentElementText(document_, "melt-transfer-status", "Could not advance the transfer trial.");
}

bool DiagnosticHud::initializePlanetMeltTransferControls(simulation::postImpact::PostImpactMeltTransferTrial& trial) {
    if (!document_) return false;
    auto controls = std::make_unique<PlanetMeltTransferControls>(*document_, trial);
    if (!controls->attach()) return false;
    planetMeltTransferControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
