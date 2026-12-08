#include "settling-enthalpy-inspector/fn/ApplyCoupledSettlingReadings.hpp"

#include "settling-enthalpy/schema/CoupledSettlingState.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cstdio>
#include <string>

namespace derivean::application::ui {

namespace {

using namespace simulation::settlingEnthalpy;

void applyShellReading(Rml::ElementDocument& document, const CoupledShellReading& shell, double surfaceRadiusMeters, const char* owner) {
    const std::string prefix = std::string("coupled-") + owner;
    char formatted[96];
    const auto setField = [&](const char* suffix) {
        setDocumentElementText(document, (prefix + suffix).c_str(), formatted);
    };
    std::snprintf(formatted, sizeof(formatted), "%.2f–%.2f km", (surfaceRadiusMeters - shell.outerRadiusMeters) / 1000.0,
        (surfaceRadiusMeters - shell.innerRadiusMeters) / 1000.0);
    setField("-depth");
    std::snprintf(formatted, sizeof(formatted), "%.2f K", shell.temperatureKelvin);
    setField("-temperature");
    std::snprintf(formatted, sizeof(formatted), "%.1f%%", 100.0 * shell.dispersedMeltFraction);
    setField("-iron-melt");
    std::snprintf(formatted, sizeof(formatted), "%.1f%%", 100.0 * shell.carrierMeltFraction);
    setField("-silicate-melt");
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", shell.dispersedMassKilograms);
    setField("-iron-mass");
    std::snprintf(formatted, sizeof(formatted), "%.3f kJ/kg", shell.depositedHeatJoules /
        (1000.0 * (shell.dispersedMassKilograms + shell.carrierMassKilograms)));
    setField("-specific-heat");
}

} // namespace

void applyCoupledSettlingReadings(Rml::ElementDocument& document, const CoupledSettlingState& state) {
    applyShellReading(document, state.inner, state.outer.outerRadiusMeters, "inner");
    applyShellReading(document, state.outer, state.outer.outerRadiusMeters, "outer");
    char formatted[96];
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", state.inwardDispersedMassKilograms);
    setDocumentElementText(document, "coupled-iron-inward", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e J", state.inwardAdvectedEnthalpyJoules);
    setDocumentElementText(document, "coupled-enthalpy-inward", formatted);
    const double gravityReleased = state.initialGravitationalEnergyJoules - state.gravitationalEnergyJoules;
    const double depositedHeat = state.inner.depositedHeatJoules + state.outer.depositedHeatJoules;
    const double thermalGain = state.inner.thermalEnthalpyJoules + state.outer.thermalEnthalpyJoules - state.initialThermalEnthalpyJoules;
    std::snprintf(formatted, sizeof(formatted), "%.4e J", gravityReleased);
    setDocumentElementText(document, "coupled-gravity-released", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e J", depositedHeat);
    setDocumentElementText(document, "coupled-heat-deposited", formatted);
    if (depositedHeat == 0.0) {
        setDocumentElementText(document, "coupled-energy-residual", "—");
    } else {
        std::snprintf(formatted, sizeof(formatted), "%+.2e", (thermalGain - gravityReleased) / depositedHeat);
        setDocumentElementText(document, "coupled-energy-residual", formatted);
    }
}

} // namespace derivean::application::ui
