#pragma once

#include "MantleMapFixture.hpp"
#include "SurfaceHeightFixture.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
bool verifySurfaceHeightInspector(ui::DiagnosticHud& inspector, Rml::Context& context,
                                  const simulation::planet::PlanetState& initial,
                                  PlanetGenerationDiagnosticsReading reading, const ElementLookup& element,
                                  const ClickElement& click) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (!click("overlay-surface-height") ||
        inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::SurfaceHeight) {
        return false;
    }
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.inspector = &inspector;
    session.planetState = surfaceHeightFixture(mantleMapFixture(initial, 1), 1200.125);
    auto active = buildPlanetSessionMap(session.planetState, 2, 1, 2, -750.);
    if (!active) {
        return false;
    }
    auto& map = session.surfaceMap;
    map = std::move(*active);
    const auto text = [&](const char* identifier) {
        return element(identifier)->GetInnerRML();
    };
    const auto shows = [&](std::size_t cell, const char* expected) {
        const auto& direction = map.grid->cellDirections[cell];
        auto probe = buildProbedPlanetCell({direction.coordinateX, direction.coordinateY, direction.coordinateZ},
                                           session.planetState);
        if (!probe || probe->surfaceHeightMeters != map.surfaceHeight.values.at(cell)) {
            return false;
        }
        reading.probedCell = *probe;
        inspector.publishPlanetGenerationDiagnostics(reading);
        inspector.publishPlanetMap(true, Mode::SurfaceHeight, map, cell);
        context.Update();
        return element("overlay-surface-height")->IsClassSet("is-active") &&
               !element("volume-depth-controls")->IsVisible(true) && text("surface-map-here").contains(expected) &&
               text("probe-surface-height") == expected && text("surface-map-zero") == "0 m";
    };
    if (!shows(0, "+1200.125 m") || !shows(1, "-1200.125 m") || text("surface-map-minimum") != "-1200 m" ||
        text("surface-map-maximum") != "+1200 m" || !text("surface-map-scale-title").contains("reference sphere")) {
        return false;
    }
    inspector.resizeViewport(1600, 1200, 2.f);
    context.Update();
    const auto expected = std::string("-1.2345678901234567e-12 m");
    auto tinyPlanet = surfaceHeightFixture(initial, 1.2345678901234567e-12);
    std::swap(session.planetState, tinyPlanet);
    auto tiny = buildPlanetSessionMap(session.planetState, 3, 1, 3);
    if (!tiny) {
        return false;
    }
    std::swap(*tiny, map);
    if (!shows(map.grid->totalCellCount - 1, expected.c_str())) {
        std::fprintf(stderr, "Expected %s, got %s\n", expected.c_str(), text("probe-surface-height").c_str());
        return false;
    }
    for (const char* identifier :
         {"surface-map-scale", "surface-map-here", "probe-surface-height", "overlay-surface-height"}) {
        auto* panel = element(identifier);
        if (panel->GetScrollWidth() > panel->GetClientWidth() + 1.f) {
            std::fprintf(stderr, "Clipped height at %s\n", identifier);
            return false;
        }
    }
    inspector.resizeViewport(2880, 1800, 2.f);
    context.Update();
    std::swap(*tiny, map);
    std::swap(session.planetState, tinyPlanet);
    auto view = readPlanetView(session);
    view.hudVisible = false;
    view.layer = Mode::MantleFlow;
    view.flat = true;
    if (applyPlanetView(session, view)) {
        return false;
    }
    view.depthMeters = -1200.125;
    view.flat = false;
    if (!applyPlanetView(session, view) || map.volumeDepthMeters != -750. ||
        !session.navigation.camera.orbitalFlatMapEnabled) {
        return false;
    }
    inspector.setVisible(true);
    inspector.publishPlanetMap(true, Mode::MantleFlow, map, 1);
    context.Update();
    if (!text("surface-map-here").contains("Empty") || !text("mantle-reading").contains("No silicate")) {
        return false;
    }
    inspector.publishPlanetMap(true, Mode::MantleFlow, map, 0);
    context.Update();
    if (!text("surface-map-here").contains("+1.2e-08 m/s up") || !text("mantle-reading").contains("North +4e-09")) {
        return false;
    }
    session.planetState = initial;
    map = buildPlanetSessionMap(initial, 3, 2, 1).value();
    const bool reset = shows(0, "0 m") && text("surface-map-minimum") == "0 m" && text("surface-map-maximum") == "0 m";
    std::printf("[surface-height-inspector] signed metres, zero, mixed slice and view rejection %s\n",
                reset ? "PASS" : "FAIL");
    return reset;
}

} // namespace derivean::application::test
