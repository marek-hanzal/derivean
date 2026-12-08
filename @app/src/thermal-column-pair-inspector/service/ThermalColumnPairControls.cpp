#include "thermal-column-pair-inspector/service/ThermalColumnPairControls.hpp"

#include "thermal-column-pair-inspector/constant/ReferenceThermalColumnPair.hpp"
#include "thermal-column-pair-inspector/fn/PublishThermalColumnPair.hpp"
#include "thermal-column-pair/fn/EvaluateThermalColumnPair.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>

namespace derivean::application::ui {

namespace {

constexpr std::array identifiers{"thermal-time-reset", "thermal-time-ten-days", "thermal-time-hundred-days", "thermal-time-one-year"};
constexpr std::array timeJumpsSeconds{0.0, 10.0 * orbit::secondsPerDay, 100.0 * orbit::secondsPerDay, orbit::secondsPerJulianYear};

} // namespace

ThermalColumnPairControls::ThermalColumnPairControls(Rml::ElementDocument& document)
    : document_(document), configuration_(makeReferenceThermalColumnPair()) {}

ThermalColumnPairControls::~ThermalColumnPairControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool ThermalColumnPairControls::attach() {
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)> && identifiers.size() == timeJumpsSeconds.size());
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        buttons_[index]->AddEventListener(Rml::EventId::Click, this);
    }
    setDocumentElementNumber(document_, "thermal-cell-size", "%.2f m cells", configuration_.cellSideMeters);
    return showAge(0.0);
}

bool ThermalColumnPairControls::showAge(double elapsedSeconds) {
    const auto readings = simulation::thermalColumnPair::evaluateThermalColumnPair(configuration_, elapsedSeconds);
    if (!readings || !publishThermalColumnPair(document_, *readings, configuration_.materialReference.initialTemperatureKelvin)) {
        return false;
    }
    elapsedSeconds_ = elapsedSeconds;
    setDocumentElementNumber(document_, "thermal-elapsed-time", "%.2f d", elapsedSeconds / orbit::secondsPerDay);
    return true;
}

void ThermalColumnPairControls::ProcessEvent(Rml::Event& event) {
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        if (event.GetCurrentElement() == buttons_[index]) {
            const double elapsed = index == 0 ? 0.0 : elapsedSeconds_ + timeJumpsSeconds[index];
            setDocumentElementText(document_, "thermal-column-status", showAge(elapsed) ? "" : "Step failed");
            return;
        }
    }
}

} // namespace derivean::application::ui
