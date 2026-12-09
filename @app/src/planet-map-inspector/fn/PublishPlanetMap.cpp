#include "ui/service/DiagnosticHud.hpp"

#include "planet-temperature-map/fn/SurfaceTemperaturePalette.hpp"
#include "planet-temperature-map/schema/PlanetTemperatureMap.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
    const render::world::PlanetTemperatureMap& map, double localTemperatureKelvin) {
    if (document_ == nullptr) return;
    auto* layers = document_->GetElementById("surface-map-layers");
    auto* legend = document_->GetElementById("surface-temperature-legend");
    if (!layers || !legend) return;
    const bool thermal = mode == engine::camera::OrbitalDiagnosticOverlayMode::ThermalState;
    layers->SetProperty("display", navigationOpen ? "block" : "none");
    legend->SetProperty("display", navigationOpen && thermal ? "block" : "none");
    if (auto* shearCard = document_->GetElementById("surface-shear-card")) {
        shearCard->SetProperty("display", navigationOpen ? "none" : "block");
    }
    if (!navigationOpen) return;
    document_->GetElementById("overlay-natural-surface")->SetClass("is-active", !thermal);
    document_->GetElementById("overlay-thermal-state")->SetClass("is-active", thermal);
    if (!thermal) return;
    setDocumentElementNumber(*document_, "surface-map-temperature-minimum", "%.3f K", map.minimumKelvin);
    setDocumentElementNumber(*document_, "surface-map-temperature-maximum", "%.3f K", map.maximumKelvin);
    setDocumentElementNumber(*document_, "surface-map-temperature-range", "Δ %.3f K", map.maximumKelvin - map.minimumKelvin);
    setDocumentElementNumber(*document_, "surface-map-temperature-here", "Here %.3f K", localTemperatureKelvin);
    auto* ramp = document_->GetElementById("surface-temperature-ramp");
    const int swatchCount = ramp->GetNumChildren();
    for (int swatchIndex = 0; swatchIndex < swatchCount; ++swatchIndex) {
        const double fraction = map.maximumKelvin > map.minimumKelvin && swatchCount > 1 ?
            static_cast<double>(swatchIndex) / (swatchCount - 1) : 0.5;
        const auto color = render::world::surfaceTemperatureColor(fraction) * 255.0f;
        char background[8];
        std::snprintf(background, sizeof(background), "#%02x%02x%02x", static_cast<unsigned>(std::lround(color.r)),
            static_cast<unsigned>(std::lround(color.g)), static_cast<unsigned>(std::lround(color.b)));
        ramp->GetChild(swatchIndex)->SetProperty("background-color", background);
    }
}

} // namespace derivean::application::ui
