#include "closed-settling-inspector/fn/ApplyClosedSettlingReadings.hpp"

#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"
#include "settling-enthalpy/schema/SettlingRegion.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace derivean::application::ui {

namespace {

using namespace simulation::settlingEnthalpy;

constexpr double initialTemperature = referenceCoupledSettling.initialOuterTemperatureKelvin;

[[nodiscard]] double ironVolumeFraction(const CoupledShellReading& shell) noexcept {
    const auto& material = referenceCoupledSettling.sphere.material;
    const double ironVolume = shell.dispersedMassKilograms / material.dispersedDensityKilogramsPerCubicMeter;
    const double silicateVolume = shell.carrierMassKilograms / material.carrierDensityKilogramsPerCubicMeter;
    return ironVolume / (ironVolume + silicateVolume);
}

[[nodiscard]] double warmingKelvin(const CoupledShellReading& shell) noexcept {
    return shell.temperatureKelvin - initialTemperature;
}

[[nodiscard]] double heatKilojoulesPerKilogram(const CoupledShellReading& shell) noexcept {
    return shell.depositedHeatJoules / (1000.0 * (shell.dispersedMassKilograms + shell.carrierMassKilograms));
}

template <typename Reading>
void applyProfile(Rml::ElementDocument& document, const char* identifier, const SettlingRegion& region,
    double maximum, Reading read, bool showInitial = false) {
    auto* plot = document.GetElementById(identifier);
    if (plot == nullptr) {
        return;
    }
    const double inverseRadiusPercent = 100.0 / region.shells.back().outerRadiusMeters;
    std::string markup;
    markup.reserve(region.shells.size() * (showInitial ? 185U : 95U));
    for (std::size_t shellIndex = 0; shellIndex < region.shells.size(); ++shellIndex) {
        const auto& shell = region.shells[shellIndex];
        const double left = inverseRadiusPercent * shell.innerRadiusMeters;
        const double width = inverseRadiusPercent * (shell.outerRadiusMeters - shell.innerRadiusMeters);
        const double height = maximum > 0.0 ? 100.0 * std::clamp(read(shell) / maximum, 0.0, 1.0) : 0.0;
        char shellMarkup[160];
        std::snprintf(shellMarkup, sizeof(shellMarkup),
            "<div class='settling-bar' style='left:%.6f%%;width:%.6f%%;height:%.6f%%'></div>", left, width, height);
        markup += shellMarkup;
        if (showInitial) {
            std::snprintf(shellMarkup, sizeof(shellMarkup),
                "<div class='settling-start-mark' style='left:%.6f%%;width:%.6f%%;bottom:%.6f%%'></div>",
                left, width, 100.0 * region.initialDispersedVolumeFractions[shellIndex]);
            markup += shellMarkup;
        }
    }
    plot->SetInnerRML(markup);
}

template <typename Reading>
[[nodiscard]] const CoupledShellReading& peak(const SettlingRegion& region, Reading read) {
    return *std::max_element(region.shells.begin(), region.shells.end(),
        [read](const auto& first, const auto& second) { return read(first) < read(second); });
}

} // namespace

void applyClosedSettlingReadings(Rml::ElementDocument& document, const SettlingRegion& region) {
    const auto& warmest = peak(region, warmingKelvin);
    const auto& mostHeated = peak(region, heatKilojoulesPerKilogram);
    const double maximumWarming = std::max(0.0, warmingKelvin(warmest));
    const double maximumSpecificHeat = heatKilojoulesPerKilogram(mostHeated);
    applyProfile(document, "closed-sphere-iron-profile", region, 1.0, ironVolumeFraction, true);
    applyProfile(document, "closed-sphere-temperature-profile", region, maximumWarming, warmingKelvin);
    applyProfile(document, "closed-sphere-heat-profile", region, maximumSpecificHeat, heatKilojoulesPerKilogram);
    char formatted[112];
    std::snprintf(formatted, sizeof(formatted), "Warming above %.2f K", initialTemperature);
    setDocumentElementText(document, "closed-sphere-warming-label", formatted);
    std::snprintf(formatted, sizeof(formatted), "0–%.2f K", maximumWarming);
    setDocumentElementText(document, "closed-sphere-temperature-scale", maximumWarming > 0.0 ? formatted : "0 K");
    std::snprintf(formatted, sizeof(formatted), "0–%.2f kJ/kg", maximumSpecificHeat);
    setDocumentElementText(document, "closed-sphere-heat-scale", maximumSpecificHeat > 0.0 ? formatted : "0 kJ/kg");

    const auto& before = region.initial;
    const auto& after = region.current;
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", after.dispersedMassKilograms);
    setDocumentElementText(document, "closed-sphere-iron", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", after.carrierMassKilograms);
    setDocumentElementText(document, "closed-sphere-silicate", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.1f → %.1f km",
        before.meanDispersedRadiusMeters / 1000.0, after.meanDispersedRadiusMeters / 1000.0);
    setDocumentElementText(document, "closed-sphere-mean-iron-radius", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e J", after.depositedHeatJoules);
    setDocumentElementText(document, "closed-sphere-deposited-heat", formatted);

    const double surfaceRadius = region.shells.back().outerRadiusMeters;
    if (after.depositedHeatJoules == 0.0) {
        std::snprintf(formatted, sizeof(formatted), "%.2f K throughout", initialTemperature);
        setDocumentElementText(document, "closed-sphere-warmest-layer", formatted);
        setDocumentElementText(document, "closed-sphere-most-heated-layer", "—");
    } else {
        std::snprintf(formatted, sizeof(formatted), "%.2f K at %.0f–%.0f km depth", warmest.temperatureKelvin,
            (surfaceRadius - warmest.outerRadiusMeters) / 1000.0, (surfaceRadius - warmest.innerRadiusMeters) / 1000.0);
        setDocumentElementText(document, "closed-sphere-warmest-layer", formatted);
        std::snprintf(formatted, sizeof(formatted), "%.2f kJ/kg at %.0f–%.0f km depth", heatKilojoulesPerKilogram(mostHeated),
            (surfaceRadius - mostHeated.outerRadiusMeters) / 1000.0, (surfaceRadius - mostHeated.innerRadiusMeters) / 1000.0);
        setDocumentElementText(document, "closed-sphere-most-heated-layer", formatted);
    }
    const double energyResidual =
        ((after.thermalEnthalpyJoules - before.thermalEnthalpyJoules) +
        (after.gravitationalEnergyJoules - before.gravitationalEnergyJoules)) / before.thermalEnthalpyJoules;
    const double massResidual = std::max(std::abs(after.dispersedMassKilograms / before.dispersedMassKilograms - 1.0),
        std::abs(after.carrierMassKilograms / before.carrierMassKilograms - 1.0));
    std::snprintf(formatted, sizeof(formatted), "%.1e / %.1e", massResidual, std::abs(energyResidual));
    setDocumentElementText(document, "closed-sphere-conservation-error", formatted);
}

} // namespace derivean::application::ui
