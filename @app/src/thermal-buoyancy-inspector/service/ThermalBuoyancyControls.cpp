#include "thermal-buoyancy-inspector/service/ThermalBuoyancyControls.hpp"

#include "thermal-buoyancy-inspector/fn/PublishThermalBuoyancy.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>

namespace derivean::application::ui {

namespace {

constexpr std::array identifiers{"buoyancy-neutral", "buoyancy-warmer", "buoyancy-cooler"};

} // namespace

ThermalBuoyancyControls::ThermalBuoyancyControls(Rml::ElementDocument& document, ThermalBuoyancyReference reference)
    : document_(document), reference_(reference) {}

ThermalBuoyancyControls::~ThermalBuoyancyControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool ThermalBuoyancyControls::attach() {
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)> &&
        identifiers.size() == std::tuple_size_v<decltype(reference_.sampleTemperaturesKelvin)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }
    setDocumentElementNumber(document_, "buoyancy-cell-side", "%.2f m", reference_.cellSideMeters);
    setDocumentElementNumber(document_, "buoyancy-center-depth", "%.2f m", reference_.centerDepthMeters);
    setDocumentElementNumber(document_, "buoyancy-gravity", "%.3f m/s²", reference_.gravityMetersPerSecondSquared);
    setDocumentElementNumber(document_, "buoyancy-ambient-temperature", "%.1f K", reference_.ambientTemperatureKelvin);
    setDocumentElementNumber(document_, "buoyancy-ambient-density", "%.2f kg/m³", reference_.ambientDensityKilogramsPerCubicMeter);
    return selectSample(0);
}

bool ThermalBuoyancyControls::selectSample(std::size_t sampleIndex) {
    if (!publishThermalBuoyancy(document_, reference_, reference_.sampleTemperaturesKelvin[sampleIndex])) {
        return false;
    }
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        buttons_[index]->SetClass("buoyancy-selected", index == sampleIndex);
    }
    return true;
}

void ThermalBuoyancyControls::ProcessEvent(Rml::Event& event) {
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        if (event.GetCurrentElement() == buttons_[index]) {
            setDocumentElementText(document_, "buoyancy-status", selectSample(index) ? "" : "Could not evaluate sample");
            return;
        }
    }
}

} // namespace derivean::application::ui
