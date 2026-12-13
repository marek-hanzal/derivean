#pragma once

#include "MantleMapFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
bool verifyMantleInspector(ui::DiagnosticHud& inspector, Rml::Context& context,
                           const simulation::planet::PlanetState& initial, const ElementLookup& element,
                           const ClickElement& click) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.inspector = &inspector;
    session.planetState = initial;
    auto& map = session.surfaceMap;
    const auto publish = [&](Mode mode) {
        setPlanetLayer(session, mode);
        inspector.publishPlanetMap(true, session.navigation.mapMode, map, 0);
        context.Update();
    };
    const auto text = [&](const char* identifier) {
        return element(identifier)->GetInnerRML();
    };
    const auto hidden = [&] {
        return !element("overlay-mantle-flow")->IsVisible(true) && !element("overlay-mixing-heat")->IsVisible(true) &&
               !element("mantle-reading")->IsVisible(true);
    };
    const auto rejects = [&](double depth) {
        auto view = readPlanetView(session);
        view.depthMeters = depth;
        view.hudVisible = false;
        view.flat = true;
        const auto revision = map.visualRevision;
        for (auto mode : {Mode::MantleFlow, Mode::MixingHeat}) {
            view.layer = mode;
            if (!applyPlanetView(session, view) || revision != map.visualRevision ||
                session.navigation.camera.orbitalFlatMapEnabled) {
                return false;
            }
        }
        return true;
    };
    auto origin = buildPlanetSessionMap(initial, 1, 1, 1);
    if (!origin) {
        return false;
    }
    map = std::move(*origin);
    publish(Mode::Temperature);
    if (!hidden() || !rejects(750.)) {
        return false;
    }
    session.planetState = mantleMapFixture(initial, 1);
    auto active = buildPlanetSessionMap(session.planetState, 2, 1, 2);
    if (!active) {
        return false;
    }
    map = std::move(*active);
    publish(Mode::Temperature);
    if (!hidden() || !element("mantle-depth-hint")->IsVisible(true) || !rejects(0.) ||
        !rejects(map.grid->planetRadiusMeters) || !render::world::setVolumeDepth(map, 750.)) {
        return false;
    }
    publish(Mode::Temperature);
    const auto select = [&](const char* identifier, Mode mode) {
        if (!click(identifier) || inspector.consumePendingOrbitalDiagnosticOverlayMode() != mode) {
            return false;
        }
        publish(mode);
        return element("mantle-reading")->IsVisible(true) && element("volume-depth-controls")->IsVisible(true) &&
               !element("voxel-reading")->IsVisible(true) && !element("mantle-depth-hint")->IsVisible(true) &&
               text("surface-map-scale-title").contains("log") && text("mantle-reading").contains("0.25 s");
    };
    if (!select("overlay-mantle-flow", Mode::MantleFlow)) {
        return false;
    }
    inspector.resizeViewport(1600, 1200, 2.f);
    context.Update();
    const auto fitsLegend = [&] {
        const auto top = element("surface-map-scale")->GetAbsoluteOffset(Rml::BoxArea::Border).y;
        for (const char* identifier : {"surface-inspector", "surface-map-panels"}) {
            auto* panel = element(identifier);
            if (panel->GetAbsoluteOffset(Rml::BoxArea::Border).y + panel->GetBox().GetSize(Rml::BoxArea::Border).y >
                top) {
                return false;
            }
        }
        for (const char* identifier : {"overlay-mantle-flow", "overlay-mixing-heat", "surface-map-scale",
                                       "surface-map-here", "mantle-reading", "surface-map-zero"}) {
            auto* panel = element(identifier);
            if (panel->GetScrollWidth() > panel->GetClientWidth() + 1.f) {
                return false;
            }
        }
        return true;
    };
    const auto summary = text("mantle-reading");
    const auto here = text("surface-map-here");
    const bool velocity = fitsLegend() && here.contains("+1.2e-08 m/s up") && text("surface-map-zero") == "0 m/s" &&
                          summary.contains("Speed 1.3e-08") && summary.contains("East +3e-09") &&
                          summary.contains("North +4e-09") && summary.contains("Velocity at start of 0.25 s interval");
    inspector.resizeViewport(2880, 1800, 2.f);
    context.Update();
    if (!velocity || !select("overlay-mixing-heat", Mode::MixingHeat) || !text("surface-map-here").contains("-3 J") ||
        text("surface-map-zero") != "0 J" || !render::world::setVolumeDepth(map, 1'400'000.)) {
        std::fprintf(stderr, "Mantle inspector expected up 12, speed 13, east 3, north 4 nm/s. Got %s / %s\n",
                     here.c_str(), summary.c_str());
        return false;
    }
    publish(Mode::MixingHeat);
    const bool gains = text("surface-map-here").contains("+5 J");
    publish(Mode::MantleFlow);
    const bool sinks = text("surface-map-here").contains("-6e-09 m/s down");
    if (!moveVolumeSlice(session, ui::PlanetGridControlAction::Depth::Center)) {
        return false;
    }
    publish(session.navigation.mapMode);
    const bool passed = gains && sinks && hidden() && session.navigation.mapMode == Mode::Material &&
                        element("volume-depth-controls")->IsVisible(true);
    std::printf("[mantle-inspector] 800x600, signed speed components, mixing, boundary and view rejection %s\n",
                passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
