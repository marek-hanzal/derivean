#include "regional-lid-load-inspector/fn/PublishRegionalLidLoad.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

void publishRegionalLidLoadLegend(Rml::ElementDocument& document, const render::world::PlanetSurfaceMapLayer& layer,
                                  std::size_t localRegion, bool interpolated) {
    double newtonsPerUnit = 1.0;
    const char* unit = "N/m";
    if (layer.maximum >= 1e9) {
        newtonsPerUnit = 1e9;
        unit = "GN/m";
    } else if (layer.maximum >= 1e6) {
        newtonsPerUnit = 1e6;
        unit = "MN/m";
    } else if (layer.maximum >= 1e3) {
        newtonsPerUnit = 1e3;
        unit = "kN/m";
    }
    const auto publishForce = [&](const char* element, const char* label, double value) {
        char text[64];
        std::snprintf(text, sizeof(text), "%s%.4g %s", label, value / newtonsPerUnit, unit);
        setDocumentElementText(document, element, text);
    };
    const double localValue = localRegion < layer.values.size() ? layer.values[localRegion] : 0.0;
    setDocumentElementText(document, "surface-map-scale-title", "Lid force per width");
    publishForce("surface-map-minimum", "", layer.minimum);
    publishForce("surface-map-maximum", "", layer.maximum);
    publishForce("surface-map-range", "Max ", layer.maximum);
    publishForce("surface-map-here", interpolated ? "Interpolated " : "Here ", localValue);
}

void publishRegionalLidLoad(Rml::ElementDocument& document, bool visible, std::size_t localRegion,
                            const std::optional<render::world::RegionalLidLoad>& load) {
    auto* details = document.GetElementById("surface-lid-load-details");
    auto* readings = document.GetElementById("surface-lid-load-readings");
    if (!details || !readings) {
        return;
    }
    details->SetProperty("display", visible ? "block" : "none");
    if (!visible) {
        return;
    }
    readings->SetProperty("display", load ? "flex" : "none");
    if (!load) {
        setDocumentElementText(document, "surface-lid-load-heading", "No shared solid layer");
        return;
    }
    char heading[64];
    std::snprintf(heading, sizeof(heading), "Strongest border · %zu / %zu", localRegion + 1U,
                  load->neighborRegion + 1U);
    setDocumentElementText(document, "surface-lid-load-heading", heading);
    setDocumentElementNumber(document, "surface-lid-load-depth", "%.4g m", load->sharedSolidDepthMeters);
    const auto publishStress = [&](const char* element, double stressPascals) {
        const char* format = stressPascals > 0.0   ? "Tension %.4g MPa"
                             : stressPascals < 0.0 ? "Compression %.4g MPa"
                                                   : "%.4g MPa";
        setDocumentElementNumber(document, element, format, std::abs(stressPascals) / 1e6);
    };
    publishStress("surface-lid-load-here", load->stressPascals);
    publishStress("surface-lid-load-neighbor", -load->stressPascals);
    setDocumentElementNumber(document, "surface-lid-load-energy", "%.4g J/m²", load->elasticEnergyJoulesPerSquareMeter);
}

} // namespace derivean::application::ui
