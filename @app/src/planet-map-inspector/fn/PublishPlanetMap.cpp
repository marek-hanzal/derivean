#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <cmath>
#include <cstdio>
#include <format>
#include <string>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                     const render::world::PlanetSurfaceMap& map, std::size_t localCellIndex,
                                     bool hasPlanetEvents) {
    if (!document_) {
        return;
    }
    auto& document = *document_;
    const auto* layer = render::world::selectPlanetSurfaceMapLayer(map, mode);
    const auto setElementVisibility = [&](const char* identifier, bool visible) {
        if (auto* element = document.GetElementById(identifier)) {
            element->SetProperty("display", visible ? "block" : "none");
        }
    };
    setElementVisibility("surface-map-panels", navigationOpen);
    setElementVisibility("planet-event-panel", navigationOpen && hasPlanetEvents);
    setElementVisibility("surface-map-scale", navigationOpen && layer);
    if (!navigationOpen) {
        return;
    }
    for (const auto& selector : orbitalOverlaySelectors) {
        if (auto* button = document.GetElementById(selector.elementIdentifier)) {
            button->SetClass("is-active", mode == selector.overlayMode);
        }
    }
    if (!layer) {
        return;
    }

    const bool solar = mode == engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance;
    const double upperBound = render::world::surfaceMapScaleMaximum(mode, layer->maximum);
    setDocumentElementText(document, "surface-map-scale-title",
                           solar ? "Unobstructed solar irradiance" : "Voronoi cell area");
    setDocumentElementNumber(document, "surface-map-minimum", solar ? "%.0f W/m²" : "%.0f km²", layer->minimum);
    setDocumentElementNumber(document, "surface-map-maximum", solar ? "%.0f W/m²" : "%.0f km²", upperBound);
    setDocumentElementNumber(document, "surface-map-range", solar ? "Peak %.2f W/m²" : "Δ %.0f km²",
                             solar ? layer->maximum : layer->maximum - layer->minimum);
    const auto selectedValue = localCellIndex < layer->values.size()
                                   ? std::format("Cell {} · {:.{}f} {}", localCellIndex, layer->values[localCellIndex],
                                                 solar ? 2 : 0, solar ? "W/m²" : "km²")
                                   : std::string{};
    setDocumentElementText(document, "surface-map-here", selectedValue.c_str());

    if (auto* ramp = document.GetElementById("surface-map-ramp")) {
        const int swatchCount = ramp->GetNumChildren();
        for (int index = 0; index < swatchCount; ++index) {
            const double fraction =
                swatchCount > 1 && upperBound > layer->minimum ? static_cast<double>(index) / (swatchCount - 1) : 0.5;
            const auto color = render::world::surfaceMapColor(fraction, mode) * 255.0f;
            char background[8];
            std::snprintf(background, sizeof(background), "#%02x%02x%02x", static_cast<unsigned>(std::lround(color.r)),
                          static_cast<unsigned>(std::lround(color.g)), static_cast<unsigned>(std::lround(color.b)));
            ramp->GetChild(index)->SetProperty("background-color", background);
        }
    }
}

} // namespace derivean::application::ui
