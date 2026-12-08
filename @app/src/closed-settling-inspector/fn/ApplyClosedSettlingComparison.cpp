#include "closed-settling-inspector/fn/ApplyClosedSettlingComparison.hpp"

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
void applyProfile(Rml::ElementDocument& document, const std::string& identifier, const SettlingRegion& region,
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

void applyRegion(Rml::ElementDocument& document, const std::string& prefix, const SettlingRegion& region,
    double maximumWarming, double maximumSpecificHeat) {
    applyProfile(document, prefix + "-iron-profile", region, 1.0, ironVolumeFraction, true);
    applyProfile(document, prefix + "-temperature-profile", region, maximumWarming, warmingKelvin);
    applyProfile(document, prefix + "-heat-profile", region, maximumSpecificHeat, heatKilojoulesPerKilogram);
    const auto setField = [&](const char* suffix, const char* text) {
        setDocumentElementText(document, (prefix + suffix).c_str(), text);
    };
    char formatted[112];
    std::snprintf(formatted, sizeof(formatted), "0–%.2f K", maximumWarming);
    setField("-temperature-scale", formatted);
    std::snprintf(formatted, sizeof(formatted), "0–%.2f kJ/kg", maximumSpecificHeat);
    setField("-heat-scale", formatted);

    const auto& before = region.initial;
    const auto& after = region.current;
    std::snprintf(formatted, sizeof(formatted), "%.1f → %.1f km",
        before.meanDispersedRadiusMeters / 1000.0, after.meanDispersedRadiusMeters / 1000.0);
    setField("-mean-iron-radius", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e J", after.depositedHeatJoules);
    setField("-deposited-heat", formatted);

    const double surfaceRadius = region.shells.back().outerRadiusMeters;
    const auto& warmest = peak(region, warmingKelvin);
    const auto& mostHeated = peak(region, heatKilojoulesPerKilogram);
    if (after.depositedHeatJoules == 0.0) {
        std::snprintf(formatted, sizeof(formatted), "%.2f K throughout", initialTemperature);
        setField("-warmest-layer", formatted);
        setField("-most-heated-layer", "—");
    } else {
        std::snprintf(formatted, sizeof(formatted), "%.2f K at %.0f–%.0f km", warmest.temperatureKelvin,
            (surfaceRadius - warmest.outerRadiusMeters) / 1000.0, (surfaceRadius - warmest.innerRadiusMeters) / 1000.0);
        setField("-warmest-layer", formatted);
        std::snprintf(formatted, sizeof(formatted), "%.2f kJ/kg at %.0f–%.0f km", heatKilojoulesPerKilogram(mostHeated),
            (surfaceRadius - mostHeated.outerRadiusMeters) / 1000.0, (surfaceRadius - mostHeated.innerRadiusMeters) / 1000.0);
        setField("-most-heated-layer", formatted);
    }
    const double energyResidual =
        ((after.thermalEnthalpyJoules - before.thermalEnthalpyJoules) +
        (after.gravitationalEnergyJoules - before.gravitationalEnergyJoules)) / before.thermalEnthalpyJoules;
    const double massResidual = std::max(std::abs(after.dispersedMassKilograms / before.dispersedMassKilograms - 1.0),
        std::abs(after.carrierMassKilograms / before.carrierMassKilograms - 1.0));
    std::snprintf(formatted, sizeof(formatted), "%.1e / %.1e", massResidual, std::abs(energyResidual));
    setField("-conservation-error", formatted);
}

} // namespace

void applyClosedSettlingComparison(Rml::ElementDocument& document, const SettlingRegion& uniform, const SettlingRegion& seeded) {
    const double maximumWarming = std::max(0.0, std::max(warmingKelvin(peak(uniform, warmingKelvin)),
        warmingKelvin(peak(seeded, warmingKelvin))));
    const double maximumSpecificHeat = std::max(heatKilojoulesPerKilogram(peak(uniform, heatKilojoulesPerKilogram)),
        heatKilojoulesPerKilogram(peak(seeded, heatKilojoulesPerKilogram)));
    applyRegion(document, "uniform-sphere", uniform, maximumWarming, maximumSpecificHeat);
    applyRegion(document, "seeded-sphere", seeded, maximumWarming, maximumSpecificHeat);
    char formatted[106];
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", uniform.initial.dispersedMassKilograms);
    setDocumentElementText(document, "closed-sphere-iron", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", uniform.initial.carrierMassKilograms);
    setDocumentElementText(document, "closed-sphere-silicate", formatted);
    std::snprintf(formatted, sizeof(formatted), "%llu",
        static_cast<unsigned long long>(simulation::radialSegregation::referenceCompositionSeed));
    setDocumentElementText(document, "closed-sphere-seed", formatted);
}

} // namespace derivean::application::ui
