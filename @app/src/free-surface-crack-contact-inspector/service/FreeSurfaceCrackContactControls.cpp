#include "free-surface-crack-contact-inspector/service/FreeSurfaceCrackContactControls.hpp"

#include "thermal-load-transfer/schema/ThermalLoadTransfer.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "unilateral-strip-contact/fn/EvaluateUnilateralStripContact.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {
namespace {

constexpr std::array loadButtonIdentifiers{"crack-contact-pull", "crack-contact-touch", "crack-contact-compress"};
constexpr std::array loadKeys{SDLK_O, SDLK_J, SDLK_C};
// Relative to the free span at fracture. Pull preserves the captured load setting.
constexpr std::array loadMultipliers{1.0, 0.0, -1.0};

} // namespace

FreeSurfaceCrackContactControls::FreeSurfaceCrackContactControls(Rml::ElementDocument& document) noexcept
    : document_(document) {}

FreeSurfaceCrackContactControls::~FreeSurfaceCrackContactControls() {
    for (auto* button : loadButtons_) {
        if (button) button->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool FreeSurfaceCrackContactControls::attach() {
    std::array<Rml::Element*, loadButtonIdentifiers.size()> buttons{};
    std::ranges::transform(loadButtonIdentifiers, buttons.begin(),
        [&](const char* identifier) { return document_.GetElementById(identifier); });
    if (std::ranges::any_of(buttons, [](const auto* button) { return button == nullptr; })) return false;
    loadButtons_ = buttons;
    for (auto* button : loadButtons_) button->AddEventListener(Rml::EventId::Click, this);
    publish();
    return true;
}

void FreeSurfaceCrackContactControls::ProcessEvent(Rml::Event& event) {
    const auto button = std::ranges::find(loadButtons_, event.GetCurrentElement());
    if (button != loadButtons_.end()) selectLoad(static_cast<std::size_t>(button - loadButtons_.begin()));
}

bool FreeSurfaceCrackContactControls::handleKey(SDL_Keycode key) {
    const auto load = std::ranges::find(loadKeys, key);
    if (load == loadKeys.end()) return false;
    selectLoad(static_cast<std::size_t>(load - loadKeys.begin()));
    return true;
}

void FreeSurfaceCrackContactControls::selectLoad(std::size_t load) {
    if (!restraint_) return;
    selectedLoad_ = load;
    publish();
}

void FreeSurfaceCrackContactControls::setReference(const simulation::thermalLoadTransfer::ThermalLoadTransfer* transfer) {
    // The transfer is captured once per cooling run. Reset clears it before a new sample can arrive.
    const bool ready = transfer && transfer->weakStripOpens;
    if (ready == restraint_.has_value()) return;
    selectedLoad_ = 0;
    if (ready) {
        restraint_ = transfer->restraint;
        openReferenceEnergyJoules_ = transfer->elasticEnergyAfterJoules;
    } else {
        restraint_.reset();
        openReferenceEnergyJoules_ = 0.0;
    }
    publish();
}

void FreeSurfaceCrackContactControls::publish() {
    const auto reading = restraint_ ? simulation::unilateralStripContact::evaluateUnilateralStripContact(
        restraint_->connectorStiffnessNewtonsPerMeter, restraint_->stripStiffnessNewtonsPerMeter,
        restraint_->restrainedContractionMeters * loadMultipliers[selectedLoad_]) : std::nullopt;
    for (std::size_t load = 0; load < loadButtons_.size(); ++load) {
        auto* button = loadButtons_[load];
        button->SetClass("is-active", reading && load == selectedLoad_);
        if (reading) button->RemoveAttribute("disabled");
        else button->SetAttribute("disabled", true);
    }

    const char* status = restraint_ ? "Could not solve contact" : "Waiting for first cut";
    char gap[32] = "—";
    char force[32] = "—";
    char work[32] = "—";
    if (reading) {
        if (reading->totalGapMeters > 0.0) status = "Open";
        else if (reading->contactCompressionNewtons > 0.0) status = "Closed under compression";
        else status = "Touching at zero load";
        std::snprintf(gap, sizeof(gap), "%.3f mm", reading->totalGapMeters * 1000.0);
        std::snprintf(force, sizeof(force), "%.3f kN", reading->contactCompressionNewtons / 1000.0);
        std::snprintf(work, sizeof(work), "%+.3f J", reading->elasticEnergyJoules - openReferenceEnergyJoules_);
    }
    setDocumentElementText(document_, "crack-contact-status", status);
    setDocumentElementText(document_, "crack-contact-gap", gap);
    setDocumentElementText(document_, "crack-contact-force", force);
    setDocumentElementText(document_, "crack-contact-work", work);
}

} // namespace derivean::application::ui
