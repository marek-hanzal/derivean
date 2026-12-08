#include "settling-interface-inspector/fn/ApplySettlingInterfaceReadings.hpp"

#include "settling-interface/schema/SettlingInterfaceCoolingState.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>
#include <numbers>
#include <string>

namespace derivean::application::ui {

namespace {

void applyLayer(Rml::ElementDocument& document, const simulation::settlingEnthalpy::CoupledShellReading& shell,
    double surfaceRadius, double surfaceArea, const std::string& prefix) {
    char formatted[96];
    const auto setField = [&](const char* suffix) {
        setDocumentElementText(document, (prefix + suffix).c_str(), formatted);
    };
    std::snprintf(formatted, sizeof(formatted), "%.0f–%.0f mm deep",
        (surfaceRadius - shell.outerRadiusMeters) * 1000.0, (surfaceRadius - shell.innerRadiusMeters) * 1000.0);
    setField("-depth");
    std::snprintf(formatted, sizeof(formatted), "%.2f K", shell.temperatureKelvin);
    setField("-temperature");
    std::snprintf(formatted, sizeof(formatted), "%.1f%%", shell.dispersedMeltFraction * 100.0);
    setField("-iron-melt");
    std::snprintf(formatted, sizeof(formatted), "%.1f%%", shell.carrierMeltFraction * 100.0);
    setField("-silicate-melt");
    std::snprintf(formatted, sizeof(formatted), "%.3f kg/m²", shell.dispersedMassKilograms / surfaceArea);
    setField("-iron-stock");
}

} // namespace

void applySettlingInterfaceReadings(Rml::ElementDocument& document,
    const simulation::settlingInterface::SettlingInterfaceCoolingState& state) {
    const double radius = state.outer.outerRadiusMeters;
    const double area = 4.0 * std::numbers::pi * radius * radius;
    applyLayer(document, state.outer, radius, area, "interface-outer");
    applyLayer(document, state.inner, radius, area, "interface-inner");
    char formatted[96];
    const auto setReading = [&](const char* identifier, const char* format, double value) {
        std::snprintf(formatted, sizeof(formatted), format, value);
        setDocumentElementText(document, identifier, formatted);
    };
    setReading("interface-flow", "%.3f kg/(m²·s)", state.currentInwardFlowKilogramsPerSquareMeterSecond);
    setReading("interface-transferred", "%.3f kg/m²", state.displacedMassKilogramsPerSquareMeter);
    setReading("interface-surface-temperature", "%.2f K", state.surfaceTemperatureKelvin);
    setReading("interface-heat-deposited", "%.3f J/m²", state.localGravitationalHeatJoulesPerSquareMeter);
    setReading("interface-radiated", "%.4e J/m²", state.emittedJoulesPerSquareMeter);
    setReading("interface-energy-error", "%+.2e J/m²", state.materialEnthalpyChangeJoulesPerSquareMeter +
        state.bindingEnergyChangeJoulesPerSquareMeter + state.emittedJoulesPerSquareMeter);
}

} // namespace derivean::application::ui
