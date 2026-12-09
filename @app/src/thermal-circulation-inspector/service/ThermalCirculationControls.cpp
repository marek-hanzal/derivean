#include "thermal-circulation-inspector/service/ThermalCirculationControls.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "thermal-circulation-inspector/fn/MakeThermalCirculationLoop.hpp"
#include "thermal-circulation-inspector/fn/PublishThermalCirculation.hpp"
#include "thermal-circulation/fn/EvaluateThermalCirculation.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

namespace {

constexpr std::array caseIdentifiers{"circulation-equal", "circulation-left-warmer", "circulation-right-warmer"};
constexpr std::array temperatureIndices{std::pair{0, 0}, std::pair{1, 2}, std::pair{2, 1}};
constexpr std::array checkpointIdentifiers{
    "circulation-release", "circulation-startup", "circulation-one-hour", "circulation-one-day",
    "circulation-ten-days", "circulation-twenty-days", "circulation-forty-days"};
// The submillisecond checkpoint samples the relaxation of the reference slit.
constexpr std::array checkpointSeconds{0.0, 0.00025, orbit::secondsPerDay / 24.0, orbit::secondsPerDay,
    10.0 * orbit::secondsPerDay, 20.0 * orbit::secondsPerDay, 40.0 * orbit::secondsPerDay};

bool attachButtons(Rml::ElementDocument& document, Rml::EventListener& listener, auto& buttons, const auto& identifiers) {
    for (std::size_t index = 0; index < buttons.size(); ++index) {
        auto* button = document.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons[index] = button;
        button->AddEventListener(Rml::EventId::Click, &listener);
    }
    return true;
}

void detachButtons(Rml::EventListener& listener, const auto& buttons) {
    for (auto* button : buttons) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, &listener);
        }
    }
}

void setSelected(const auto& buttons, std::size_t selection) {
    for (std::size_t index = 0; index < buttons.size(); ++index) {
        buttons[index]->SetClass("circulation-selected", index == selection);
    }
}

} // namespace

ThermalCirculationControls::ThermalCirculationControls(Rml::ElementDocument& document, ThermalBuoyancyReference reference)
    : document_(document), reference_(reference) {}

ThermalCirculationControls::~ThermalCirculationControls() {
    detachButtons(*this, caseButtons_);
    detachButtons(*this, checkpointButtons_);
}

bool ThermalCirculationControls::attach() {
    static_assert(caseIdentifiers.size() == temperatureIndices.size() &&
        caseIdentifiers.size() == std::tuple_size_v<decltype(caseButtons_)>);
    static_assert(checkpointIdentifiers.size() == checkpointSeconds.size() &&
        checkpointIdentifiers.size() == std::tuple_size_v<decltype(checkpointButtons_)>);
    return attachButtons(document_, *this, caseButtons_, caseIdentifiers) &&
        attachButtons(document_, *this, checkpointButtons_, checkpointIdentifiers) && select(0, 0);
}

bool ThermalCirculationControls::select(std::size_t caseIndex, std::size_t checkpointIndex) {
    const auto [leftIndex, rightIndex] = temperatureIndices[caseIndex];
    const double leftTemperature = reference_.sampleTemperaturesKelvin[leftIndex];
    const double rightTemperature = reference_.sampleTemperaturesKelvin[rightIndex];
    const auto loop = makeThermalCirculationLoop(reference_, leftTemperature, rightTemperature);
    const auto readings = loop ? simulation::thermalCirculation::evaluateThermalCirculation(*loop, checkpointSeconds[checkpointIndex]) :
        std::nullopt;
    if (!readings || !publishThermalCirculation(document_, *loop, *readings, leftTemperature, rightTemperature)) {
        return false;
    }
    caseIndex_ = caseIndex;
    checkpointIndex_ = checkpointIndex;
    setSelected(caseButtons_, caseIndex_);
    setSelected(checkpointButtons_, checkpointIndex_);
    return true;
}

void ThermalCirculationControls::ProcessEvent(Rml::Event& event) {
    for (std::size_t index = 0; index < caseButtons_.size(); ++index) {
        if (event.GetCurrentElement() == caseButtons_[index]) {
            setDocumentElementText(document_, "circulation-status", select(index, checkpointIndex_) ? "" : "Could not evaluate loop");
            return;
        }
    }
    for (std::size_t index = 0; index < checkpointButtons_.size(); ++index) {
        if (event.GetCurrentElement() == checkpointButtons_[index]) {
            setDocumentElementText(document_, "circulation-status", select(caseIndex_, index) ? "" : "Could not evaluate loop");
            return;
        }
    }
}

} // namespace derivean::application::ui
