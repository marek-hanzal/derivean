#include "thermal-column-pair-inspector/fn/PublishThermalColumnPair.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

[[nodiscard]] bool setCellTemperature(Rml::ElementDocument& document, const char* cellIdentifier,
    const char* valueIdentifier, double temperatureKelvin, double referenceTemperatureKelvin) {
    auto* cell = document.GetElementById(cellIdentifier);
    if (cell == nullptr) {
        return false;
    }
    // A common display scale lets the two columns be compared without changing their physical state.
    const double warmth = std::clamp(temperatureKelvin / referenceTemperatureKelvin, 0.0, 1.0);
    const auto channel = [warmth](double cold, double hot) { return static_cast<int>(std::lround(std::lerp(cold, hot, warmth))); };
    char color[32];
    std::snprintf(color, sizeof(color), "rgb(%d,%d,%d)", channel(31, 194), channel(51, 100), channel(81, 37));
    setDocumentElementNumber(document, valueIdentifier, "%.1f K", temperatureKelvin);
    return cell->SetProperty("background-color", color);
}

} // namespace

bool publishThermalColumnPair(Rml::ElementDocument& document,
    const simulation::thermalColumnPair::ThermalColumnPairReadings& readings, double referenceTemperatureKelvin) {
    if (!setCellTemperature(document, "thermal-first-upper", "thermal-first-upper-value", readings.first.upperTemperatureKelvin,
            referenceTemperatureKelvin) ||
        !setCellTemperature(document, "thermal-first-lower", "thermal-first-lower-value", readings.first.lowerTemperatureKelvin,
            referenceTemperatureKelvin) ||
        !setCellTemperature(document, "thermal-second-upper", "thermal-second-upper-value", readings.second.upperTemperatureKelvin,
            referenceTemperatureKelvin) ||
        !setCellTemperature(document, "thermal-second-lower", "thermal-second-lower-value", readings.second.lowerTemperatureKelvin,
            referenceTemperatureKelvin)) {
        return false;
    }
    setDocumentElementNumber(document, "thermal-first-surface-value", "%.1f K", readings.first.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "thermal-second-surface-value", "%.1f K", readings.second.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "thermal-lateral-energy", "%.3f GJ/m²", readings.firstToSecondJoulesPerSquareMeter / 1e9);
    setDocumentElementNumber(document, "thermal-emitted-energy", "%.3f GJ/m²",
        (readings.first.emittedEnergyJoulesPerSquareMeter + readings.second.emittedEnergyJoulesPerSquareMeter) / 1e9);
    setDocumentElementNumber(document, "thermal-energy-residual", "%+.2e J/m²", readings.energyResidualJoulesPerSquareMeter);
    return true;
}

} // namespace derivean::application::ui
