#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "regional-lid-load-inspector/fn/PublishRegionalLidLoad.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
    const render::world::PlanetSurfaceMap& map, std::size_t localRegion) {
    if (document_ == nullptr) return;
    auto* panels = document_->GetElementById("surface-map-panels");
    auto* legend = document_->GetElementById("surface-map-scale");
    if (!panels || !legend) return;
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    const auto* layer = render::world::selectPlanetSurfaceMapLayer(map, mode);
    panels->SetProperty("display", navigationOpen ? "block" : "none");
    legend->SetProperty("display", navigationOpen && layer ? "block" : "none");
    if (auto* shearCard = document_->GetElementById("surface-shear-card")) {
        shearCard->SetProperty("display", navigationOpen ? "none" : "block");
    }
    publishRegionalLidLoad(*document_, navigationOpen && mode == LidLoad, localRegion, map.strongestLidLoads[localRegion]);
    if (!navigationOpen) return;
    document_->GetElementById("overlay-natural-surface")->SetClass("is-active", mode == NaturalSurface);
    document_->GetElementById("overlay-thermal-state")->SetClass("is-active", mode == ThermalState);
    document_->GetElementById("overlay-cooling-relief")->SetClass("is-active", mode == CoolingRelief);
    document_->GetElementById("overlay-lid-load")->SetClass("is-active", mode == LidLoad);
    if (!layer) return;
    if (mode == LidLoad) {
        publishRegionalLidLoadLegend(*document_, *layer, localRegion);
    } else {
        const bool elevation = mode == CoolingRelief;
        const bool fineElevation = elevation && std::abs(layer->minimum) < 1.0 && std::abs(layer->maximum) < 1.0;
        const char* valueFormat = elevation ? (fineElevation ? "%.6f m" : "%.2f m") : "%.3f K";
        const char* rangeFormat = elevation ? (fineElevation ? "Span %.6f m" : "Span %.2f m") : "Δ %.3f K";
        const char* locationFormat = elevation ? (fineElevation ? "Here %.6f m" : "Here %.2f m") : "Here %.3f K";
        setDocumentElementText(*document_, "surface-map-scale-title", elevation ? "Surface shift since impact" : "Surface temperature");
        setDocumentElementNumber(*document_, "surface-map-minimum", valueFormat, layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", valueFormat, layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", rangeFormat, layer->maximum - layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-here", locationFormat, layer->values[localRegion]);
    }
    auto* ramp = document_->GetElementById("surface-map-ramp");
    const int swatchCount = ramp->GetNumChildren();
    for (int swatchIndex = 0; swatchIndex < swatchCount; ++swatchIndex) {
        const double fraction = layer->maximum > layer->minimum && swatchCount > 1 ?
            static_cast<double>(swatchIndex) / (swatchCount - 1) : 0.5;
        const auto color = render::world::surfaceMapColor(fraction) * 255.0f;
        char background[8];
        std::snprintf(background, sizeof(background), "#%02x%02x%02x", static_cast<unsigned>(std::lround(color.r)),
            static_cast<unsigned>(std::lround(color.g)), static_cast<unsigned>(std::lround(color.b)));
        ramp->GetChild(swatchIndex)->SetProperty("background-color", background);
    }
}

} // namespace derivean::application::ui
