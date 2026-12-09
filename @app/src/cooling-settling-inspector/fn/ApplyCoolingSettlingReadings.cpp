#include "cooling-settling-inspector/fn/ApplyCoolingSettlingReadings.hpp"

#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>

namespace derivean::application::ui {

namespace {

using simulation::coolingSettlingSphere::CoupledSphereShellReading;
using simulation::coolingSettlingSphere::CoupledSphereState;

[[nodiscard]] double depthPercent(double depth, double scale, double radius) noexcept {
    return 100.0 * std::log1p(depth / scale) / std::log1p(radius / scale);
}

void applyProfiles(Rml::ElementDocument& document, const CoupledSphereState& state) {
    auto* phases = document.GetElementById("coupled-sphere-phase-plot");
    auto* flux = document.GetElementById("coupled-sphere-flux-plot");
    auto* depthAxis = document.GetElementById("coupled-sphere-depth-axis");
    if (phases == nullptr || flux == nullptr || depthAxis == nullptr) {
        return;
    }
    const double scale = state.shells.front().innerDepthMeters;
    const double radius = state.shells.back().innerDepthMeters;
    const double maximumFlux = std::ranges::max_element(state.shells,
        {}, &CoupledSphereShellReading::inwardDispersedFluxKilogramsPerSquareMeterSecond)->inwardDispersedFluxKilogramsPerSquareMeterSecond;
    std::string phaseMarkup;
    std::string fluxMarkup;
    phaseMarkup.reserve(state.shells.size() * 170U);
    fluxMarkup.reserve(state.shells.size() * 95U);
    char formatted[208];
    for (const auto& shell : state.shells) {
        const double left = depthPercent(shell.outerDepthMeters, scale, radius);
        const double width = depthPercent(shell.innerDepthMeters, scale, radius) - left;
        std::snprintf(formatted, sizeof(formatted),
            "<div class='sphere-profile-bar' style='left:%.6f%%;width:%.6f%%;height:%.6f%%'></div>"
            "<div class='sphere-carrier-mark' style='left:%.6f%%;width:%.6f%%;bottom:%.6f%%'></div>",
            left, width, shell.dispersedMeltFraction * 100.0, left, width, shell.carrierMeltFraction * 100.0);
        phaseMarkup += formatted;
        const double fluxHeight = maximumFlux > 0.0 ? 100.0 * shell.inwardDispersedFluxKilogramsPerSquareMeterSecond / maximumFlux : 0.0;
        std::snprintf(formatted, sizeof(formatted),
            "<div class='sphere-profile-bar' style='left:%.6f%%;width:%.6f%%;height:%.6f%%'></div>", left, width, fluxHeight);
        fluxMarkup += formatted;
    }
    if (state.solidCarrierLayerDepthMeters > 0.0) {
        std::snprintf(formatted, sizeof(formatted), "<div class='sphere-solid-boundary' style='left:%.6f%%'></div>",
            depthPercent(state.solidCarrierLayerDepthMeters, scale, radius));
        phaseMarkup += formatted;
    }
    phases->SetInnerRML(phaseMarkup);
    flux->SetInnerRML(fluxMarkup);
    std::snprintf(formatted, sizeof(formatted), "0–%.2f kg/(m²·s)", maximumFlux);
    setDocumentElementText(document, "coupled-sphere-flux-scale", formatted);
    const std::array<double, 4> depths{0.001, 0.01, 1.0, 1000.0};
    const std::array<const char*, 4> labels{"1 mm", "1 cm", "1 m", "1 km"};
    std::string markers = "<span class='sphere-depth-surface'>0</span><span class='sphere-depth-center'>Center</span>";
    for (std::size_t marker = 0; marker < depths.size(); ++marker) {
        std::snprintf(formatted, sizeof(formatted), "<span class='sphere-depth-mark' style='left:%.4f%%'>%s</span>",
            depthPercent(depths[marker], scale, radius), labels[marker]);
        markers += formatted;
    }
    depthAxis->SetInnerRML(markers);
}

void applyProbe(Rml::ElementDocument& document, const CoupledSphereState& state, double depthMeters, const std::string& prefix) {
    const auto shell = std::ranges::lower_bound(state.shells, depthMeters, {}, &CoupledSphereShellReading::innerDepthMeters);
    if (shell == state.shells.end()) {
        return;
    }
    char formatted[96];
    const auto setField = [&](const char* suffix) {
        setDocumentElementText(document, (prefix + suffix).c_str(), formatted);
    };
    if (depthMeters < 1.0) {
        std::snprintf(formatted, sizeof(formatted), "%.2f mm deep", shell->innerDepthMeters * 1000.0);
    } else {
        std::snprintf(formatted, sizeof(formatted), "%.2f km deep", shell->innerDepthMeters / 1000.0);
    }
    setField("-depth");
    std::snprintf(formatted, sizeof(formatted), "%.1f%%", 100.0 * shell->dispersedMeltFraction);
    setField("-melt");
    std::snprintf(formatted, sizeof(formatted), "%.3f kg/(m²·s)", shell->inwardDispersedFluxKilogramsPerSquareMeterSecond);
    setField("-flux");
}

} // namespace

void applyCoolingSettlingReadings(Rml::ElementDocument& document, const CoupledSphereState& state) {
    applyProfiles(document, state);
    applyProbe(document, state, 0.001, "coupled-sphere-shallow");
    applyProbe(document, state, 1000.0, "coupled-sphere-deep");
    char formatted[96];
    const auto setReading = [&](const char* identifier, const char* format, double value) {
        std::snprintf(formatted, sizeof(formatted), format, value);
        setDocumentElementText(document, identifier, formatted);
    };
    const double solidDepth = state.solidCarrierLayerDepthMeters;
    if (solidDepth < 0.01) {
        setReading("coupled-sphere-solid-layer", "%.2f mm", 1000.0 * solidDepth);
    } else if (solidDepth < 1.0) {
        setReading("coupled-sphere-solid-layer", "%.2f cm", 100.0 * solidDepth);
    } else {
        setReading("coupled-sphere-solid-layer", "%.2f m", solidDepth);
    }
    setReading("coupled-sphere-surface-temperature", "%.2f K", state.surfaceTemperatureKelvin);
    setReading("coupled-sphere-energy-to-space", "%.4e J", state.emittedJoules);
    setReading("coupled-sphere-gravity-heat", "%.4e J", state.depositedHeatJoules);
    const double energyScale = std::max(state.depositedHeatJoules, state.emittedJoules);
    if (energyScale > 0.0) {
        setReading("coupled-sphere-energy-error", "%+.2e", (state.enthalpyChangeJoules + state.bindingEnergyChangeJoules +
            state.emittedJoules) / energyScale);
    } else {
        setDocumentElementText(document, "coupled-sphere-energy-error", "—");
    }
}

} // namespace derivean::application::ui
