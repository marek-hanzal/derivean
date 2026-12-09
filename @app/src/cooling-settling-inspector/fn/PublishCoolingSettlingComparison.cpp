#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-sphere/constant/ReferenceCoolingSettlingSphere.hpp"
#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <algorithm>
#include <string>

namespace derivean::application::ui {

namespace {

using simulation::coolingSettlingSphere::CoupledSphereState;

void publishColumn(Rml::ElementDocument& document, const CoupledSphereState& state, const std::string& prefix) {
    const auto set = [&](const char* measure, const char* format, double value) {
        setDocumentElementNumber(document, (prefix + measure).c_str(), format, value);
    };
    set("-temperature", "%.3f K", state.surfaceTemperatureKelvin);
    set("-solid-layer", "%.3f mm", 1000.0 * state.solidCarrierLayerDepthMeters);
    set("-convection-flux", "%.1f W/m²", state.convection.peakOutwardFluxWattsPerSquareMeter);
    if (state.convection.peakOutwardFluxWattsPerSquareMeter > 0.0) {
        set("-convection-depth", "%.2f cm", 100.0 * state.convection.peakFluxDepthMeters);
    } else {
        setDocumentElementText(document, (prefix + "-convection-depth").c_str(), "—");
    }
    set("-radiation", "%.5e J", state.emittedJoules);
    set("-iron", "%.5e kg", state.dispersedMassKilograms);
    set("-silicate", "%.5e kg", state.carrierMassKilograms);
    const double energyScale = std::max(state.depositedHeatJoules, state.emittedJoules);
    if (energyScale > 0.0) {
        set("-energy-error", "%+.2e", (state.enthalpyChangeJoules + state.bindingEnergyChangeJoules + state.emittedJoules) / energyScale);
    } else {
        setDocumentElementText(document, (prefix + "-energy-error").c_str(), "—");
    }
}

} // namespace

void DiagnosticHud::updateCoolingSettlingComparison(const CoupledSphereState& conductive, const CoupledSphereState& convecting) {
    if (document_ == nullptr) {
        return;
    }
    setDocumentElementNumber(*document_, "sphere-comparison-initial-temperature", "%.1f K",
        simulation::coolingSettlingSphere::referenceCoolingSettlingMixture.initialOuterTemperatureKelvin);
    publishColumn(*document_, conductive, "sphere-conductive");
    publishColumn(*document_, convecting, "sphere-convecting");
}

} // namespace derivean::application::ui
