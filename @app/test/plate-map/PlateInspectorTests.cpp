#include "PlateFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>
#include <format>

namespace derivean::application::test {

bool verifyPlateInspector(const render::device::GraphicsDevice& graphicsDevice,
                          const simulation::planet::PlanetState& planet) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    using Depth = ui::PlanetGridControlAction::Depth;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 800, 600, 1.f) || !inspector.initializePlanetSurfaceInspector() ||
        !inspector.initializePlanetGridControls()) {
        return false;
    }
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.inspector = &inspector;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetState = planet;
    inspector.togglePlanetSurfaceInspector();
    inspector.publishPlanetSurfaceOverlay(true, false, false, true, false, false, 0.,
                                          PlanetSessionStage::GenerationInspector, session.launchMode);
    auto& map = session.surfaceMap;
    map = buildPlanetSessionMap(smallMapFixture().value(), 1, 1, 1).value();
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    const auto element = [&](const char* name) {
        return context->GetDocument(0)->GetElementById(name);
    };
    const auto text = [&](const char* name) {
        return element(name)->GetInnerRML();
    };
    const auto publish = [&](std::size_t cell) {
        inspector.publishPlanetMap(true, session.navigation.mapMode, map, cell);
        context->Update();
    };
    auto settings = readPlanetView(session);
    settings.layer = Mode::Plates;
    settings.depthMeters = 750.;
    settings.flat = true;
    settings.hudVisible = false;
    publish(samplePlateCell);
    auto* button = element("overlay-plates");
    if (button->IsVisible(true) || !applyPlanetView(session, settings) || map.volumeDepthMeters != 0. ||
        session.navigation.mapMode == Mode::Plates || session.navigation.camera.orbitalFlatMapEnabled) {
        std::fprintf(stderr, "Plates must reject the entire view change at year zero.\n");
        return false;
    }
    map = buildPlanetSessionMap(planet, 2, 1, 2).value();
    if (const auto* error = applyPlanetView(session, settings)) {
        std::fprintf(stderr, "Plate view rejected: %s\n", error);
        return false;
    }
    inspector.setVisible(true);
    inspector.publishPlanetGridControls(true, map.grid->panelWidth, map.grid->totalCellCount, false);
    publish(samplePlateCell);
    auto* controls = element("surface-map-panels");
    controls->SetScrollTop(controls->GetScrollHeight());
    context->Update();
    const auto center =
        button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
    if (!inspector.processMouseButtonDown(center.x, center.y, 0) ||
        !inspector.processMouseButtonUp(center.x, center.y, 0) ||
        inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::Plates || !button->IsClassSet("is-active")) {
        std::fprintf(stderr, "Plates button unreachable at %.1f,%.1f\n", center.x, center.y);
        return false;
    }
    const auto& survey = *map.mantleFlow->plateSurvey;
    const auto& edge = survey.interfaces[survey.columns[samplePlateCell].interfaces[3]].edge;
    const auto contact = std::format("{} to {}", edge.first, edge.second);
    const auto contacts = text("plate-contacts");
    if (!element("volume-depth-controls")->IsVisible(true) || !element("probe-plates")->IsVisible(true) ||
        element("surface-map-ramp")->IsVisible(true) || !text("plate-key").contains("Sliding") ||
        text("surface-map-here") != "Region 0" || !text("plate-motion").contains("Layer 3 · 1e-09 at 090°") ||
        !contacts.contains(contact) || !contacts.contains("Normal +2e-09 · Slip -1e-09") ||
        !contacts.contains("Region 0 · 1e-09") || !contacts.contains("Region 400 · 3.162e-09") ||
        !text("plate-markers").contains("No material marker")) {
        std::fprintf(stderr, "Missing plate data: %s %s %s\n", text("plate-motion").c_str(), contacts.c_str(),
                     text("plate-markers").c_str());
        return false;
    }
    const auto layout = [&] {
        const auto top = element("surface-map-scale")->GetAbsoluteOffset(Rml::BoxArea::Border).y;
        for (const auto* name : {"surface-map-panels", "surface-inspector", "surface-map-scale", "plate-scale",
                                 "plate-key", "plate-motion", "plate-contacts", "plate-markers"}) {
            auto* panel = element(name);
            const auto bottom =
                panel->GetAbsoluteOffset(Rml::BoxArea::Border).y + panel->GetBox().GetSize(Rml::BoxArea::Border).y;
            if (panel->GetScrollWidth() > panel->GetClientWidth() + 1.f ||
                ((panel == controls || panel == element("surface-inspector")) && bottom > top)) {
                std::fprintf(stderr, "Plate layout %s: width %.1f/%.1f bottom %.1f, scale top %.1f\n", name,
                             panel->GetScrollWidth(), panel->GetClientWidth(), bottom, top);
                return false;
            }
        }
        return true;
    };
    if (!layout() || !moveVolumeSlice(session, Depth::InnerBoundary) || !moveVolumeSlice(session, Depth::Inward)) {
        return false;
    }
    inspector.resizeViewport(1600, 1200, 2.f);
    publish(edge.second);
    if (!layout() || !text("plate-motion").contains("Layer 2 · 2e-09 at 000°") ||
        !text("plate-contacts").contains(contact) || !text("plate-contacts").contains("Normal +2e-09 · Slip -1e-09") ||
        !text("plate-markers").contains("Marker #7 · Cell " + contact) ||
        !text("plate-markers").contains("Surface offset") || !text("plate-markers").contains("Marker #9 · New")) {
        std::fprintf(stderr, "Reversed probe or bad depth: %s %s\n", text("plate-motion").c_str(),
                     text("plate-contacts").c_str());
        return false;
    }
    if (!moveVolumeSlice(session, Depth::Center)) {
        return false;
    }
    publish(100);
    if (session.navigation.mapMode != Mode::Plates || !text("plate-motion").contains("No silicate") ||
        text("surface-map-here") != "Unconnected") {
        return false;
    }
    auto flow = std::make_shared<simulation::planet::MantleFlow>(*map.mantleFlow);
    auto liquid = std::make_shared<simulation::planet::PlateSurvey>(survey);
    for (auto& column : liquid->columns) {
        column.region.reset();
    }
    liquid->markerIndices.clear();
    std::ranges::fill(liquid->markerOffsets, 0U);
    flow->plateSurvey = liquid;
    map.mantleFlow = flow;
    publish(100);
    if (!text("plate-scale").contains("No coherent regions") || !text("plate-key").contains("No plate boundaries")) {
        return false;
    }
    setPlanetLayer(session, Mode::Material);
    publish(100);
    const bool hidden = !element("probe-plates")->IsVisible(true) && !element("plate-legend")->IsVisible(true);
    std::printf("[plate-inspector] first/second, layer 3/2/core, marker crossing, 800x600 at 1x and 2x %s\n",
                hidden ? "PASS" : "FAIL");
    return hidden;
}

} // namespace derivean::application::test
