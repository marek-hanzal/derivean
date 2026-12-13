#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <format>
#include <string>

namespace derivean::application::ui {

inline void publishHydrostaticProfile(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map) {
    const auto& section = *map.hydrostatics;
    const auto& grid = *map.grid;
    const auto row = [](const char* name, double depthMeters, const simulation::planet::HydrostaticSample& sample) {
        return std::format("<span class=\"profile-location\">{}</span><span>{:.6g}</span><span>{:.5g}</span>"
                           "<span>{:.5g}</span><span>{:.5g}</span>",
                           name, depthMeters / 1000., sample.gravityMetersPerSecondSquared,
                           sample.pressurePascals / 1.e9, sample.referenceDensityKilogramsPerCubicMeter);
    };
    setDocumentElementText(document, "profile-probe", row("Probe", map.volumeDepthMeters, section.selected).c_str());
    setDocumentElementText(document, "profile-surface", row("Surface", 0., section.surface).c_str());
    const double boundaryDepthMeters = grid.planetRadiusMeters - grid.sphericalRadiiMeters.front();
    setDocumentElementText(document, "profile-boundary",
                           row("Boundary", boundaryDepthMeters, section.boundary).c_str());
    setDocumentElementText(document, "profile-center", row("Center", grid.planetRadiusMeters, section.center).c_str());
}

} // namespace derivean::application::ui
