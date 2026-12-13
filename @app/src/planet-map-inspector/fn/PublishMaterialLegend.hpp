#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-map-inspector/fn/FormatMaterialReading.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cmath>

namespace derivean::application::ui {

inline std::string mapColorCode(glm::vec3 color) {
    return std::format("#{:02x}{:02x}{:02x}", std::lround(255.f * color.r), std::lround(255.f * color.g),
                       std::lround(255.f * color.b));
}

// The numerical ramp only describes occupied points. Label the other states with their actual map colors.
inline bool publishMaterialLegend(Rml::ElementDocument& document, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                  const render::world::PlanetSurfaceMap& map) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    using State = world::MaterialState;
    bool showRamp = false;
    std::string entries;
    const auto addEntry = [&](glm::vec3 color, const std::string& label) {
        entries += std::format("<span class=\"material-swatch\" style=\"background-color: {};\"/>"
                               "<span class=\"metric-value\">{}</span>",
                               mapColorCode(color), label);
    };
    if (render::world::isSilicateLayer(mode)) {
        const auto* layer = render::world::selectPlanetSurfaceMapLayer(map, mode);
        showRamp = layer && std::isfinite(layer->minimum);
        if (layer && layer->hasUndefinedValues) {
            addEntry(render::world::undefinedSilicateColor,
                     mode == Mode::ShearStrength ? "No shear reading" : "No silicate reading");
        }
    } else {
        for (const auto& swatch : map.materialLegend) {
            const bool occupied = swatch.state == State::Single || swatch.state == State::Mixture;
            const bool noReference = mode == Mode::EnergyDeviation && occupied && !swatch.hasEnergyReference;
            if (mode != Mode::Material && occupied && !noReference) {
                showRamp = true;
                continue;
            }
            auto label = materialLabel(swatch.state, swatch.identity);
            if (swatch.state == State::Empty && mode != Mode::Material) {
                label += mode == Mode::Density ? " · 0 kg/m³" : " · Undefined";
            } else if (noReference) {
                label += " · No reference";
            }
            addEntry(swatch.color, label);
        }
    }
    if (map.volumeDepthMeters == 0. && map.materialLegend.size() == 1 &&
        map.materialLegend.front().state == State::Empty) {
        entries += "<span class=\"metric-label\">Select Inward to sample below the surface.</span>";
    }
    if (auto* legend = document.GetElementById("material-legend")) {
        legend->SetProperty("display", entries.empty() ? "none" : "flex");
        legend->SetInnerRML(entries);
    }
    return showRamp;
}

} // namespace derivean::application::ui
