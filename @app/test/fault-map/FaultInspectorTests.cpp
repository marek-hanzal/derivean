#include "FaultFixture.hpp"
#include "SurfaceHeightFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyFaultInspector(const render::device::GraphicsDevice& graphicsDevice) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    using Depth = ui::PlanetGridControlAction::Depth;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1600, 1200, 2.f) || !inspector.initializePlanetSurfaceInspector() ||
        !inspector.initializePlanetGridControls()) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    const auto element = [&](const char* name) {
        return context->GetDocument(0)->GetElementById(name);
    };
    const auto text = [&](const char* name) {
        return element(name)->GetInnerRML();
    };
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.inspector = &inspector;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetState = faultFixture();
    const auto& survey = *session.planetState.materials->faultSurvey;
    const auto cell = survey.traces.front().cellIndex;
    session.planetState = surfaceHeightFixture(session.planetState, cell % 2 == 0 ? 2. : -2.);
    const auto& direction = session.planetState.grid->cellDirections.at(cell);
    session.navigation.pickedSurfaceDirection =
        glm::dvec3(direction.coordinateX, direction.coordinateY, direction.coordinateZ);
    auto& map = session.surfaceMap;
    map = buildPlanetSessionMap(session.planetState, 1, 1, 1).value();
    inspector.togglePlanetSurfaceInspector();
    inspector.publishPlanetSurfaceOverlay(true, false, false, true, false, false, 0.,
                                          PlanetSessionStage::GenerationInspector, session.launchMode);
    inspector.publishPlanetGridControls(true, map.grid->panelWidth, map.grid->totalCellCount, false);
    const auto publish = [&](Mode mode, std::size_t selected) {
        setPlanetLayer(session, mode);
        inspector.publishPlanetMap(true, session.navigation.mapMode, map, selected);
        context->Update();
    };
    publish(Mode::Temperature, cell);
    auto* controls = element("surface-map-panels");
    auto* button = element("overlay-faults");
    controls->SetScrollTop(controls->GetScrollHeight());
    context->Update();
    const auto point =
        (button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border)) / 2.f;
    if (!inspector.processMouseButtonDown(point.x, point.y, 0) ||
        !inspector.processMouseButtonUp(point.x, point.y, 0) ||
        inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::Faults) {
        std::fprintf(stderr, "Fault button not reachable at %.2f, %.2f\n", point.x, point.y);
        return false;
    }
    publish(Mode::Faults, cell);
    if (!button->IsClassSet("is-active") || !element("volume-depth-controls")->IsVisible(true) ||
        !element("probe-faults")->IsVisible(true) || element("surface-map-ramp")->IsVisible(true) ||
        element("voxel-reading")->IsVisible(true) || !text("fault-key").contains("Both") ||
        !text("fault-scale").contains("0 to 5 m") || text("surface-map-here") != "2 m below surface" ||
        text("surface-map-maximum") != "Cut 2/2") {
        std::fprintf(stderr, "Missing fault controls or legend: %s %s %s\n", text("fault-scale").c_str(),
                     text("surface-map-here").c_str(), text("surface-map-maximum").c_str());
        return false;
    }
    auto* readings = element("probe-fault-sections");
    if (readings->GetNumChildren() != 2 || readings->GetChild(0)->GetNumChildren() < 4 ||
        readings->GetChild(0)->GetBox().GetSize(Rml::BoxArea::Content).y < 4 * 16.f * 2.f ||
        readings->GetChild(0)->GetAbsoluteOffset(Rml::BoxArea::Border).y +
                readings->GetChild(0)->GetBox().GetSize(Rml::BoxArea::Border).y >
            readings->GetChild(1)->GetAbsoluteOffset(Rml::BoxArea::Border).y) {
        std::fprintf(stderr, "Expected four distinct rows per fault in the probe.\n");
        return false;
    }
    const auto top = element("surface-map-scale")->GetAbsoluteOffset(Rml::BoxArea::Border).y;
    for (const auto* name : {"surface-map-panels", "surface-inspector", "surface-map-scale", "fault-key",
                             "probe-fault-sections", "fault-scale"}) {
        auto* panel = element(name);
        const auto bottom =
            panel->GetAbsoluteOffset(Rml::BoxArea::Border).y + panel->GetBox().GetSize(Rml::BoxArea::Border).y;
        if (panel->GetScrollWidth() > panel->GetClientWidth() + 1.f ||
            ((panel == controls || panel == element("surface-inspector")) && bottom > top)) {
            std::fprintf(stderr, "Clipping %s width %.0f/%.0f bottom %.0f legend %.0f\n", name, panel->GetScrollWidth(),
                         panel->GetClientWidth(), bottom, top);
            return false;
        }
    }
    const auto step = [&](Depth action, double expected, const char* count) {
        if (!moveVolumeSlice(session, action)) {
            return false;
        }
        publish(Mode::Faults, cell);
        if (map.volumeDepthMeters == expected && text("surface-map-maximum") == count) {
            return true;
        }
        std::fprintf(stderr, "Got %.12g m, %s. Expected %.12g m, %s\n", map.volumeDepthMeters,
                     text("surface-map-maximum").c_str(), expected, count);
        return false;
    };
    if (!step(Depth::Inward, 123., "Cut 2/2") || !step(Depth::InnerBoundary, 248., "Cut 2/2") ||
        !step(Depth::Inward, 438., "Cut 1/2")) {
        return false;
    }
    const auto sections = text("probe-fault-sections");
    if (!sections.contains("#703 · Tension · Outside cut") || !sections.contains("#704 · Shear · In cut") ||
        !sections.contains("Opening 5 m") || !sections.contains("Along -4 m · Up +3 m") ||
        !step(Depth::InnerBoundary, 878., "Cut 1/2") || !step(Depth::Center, map.grid->planetRadiusMeters, "Cut 0/2")) {
        std::fprintf(stderr, "Incorrect slice readings: %s\n", sections.c_str());
        return false;
    }
    publish(Mode::Faults, survey.traces[2].cellIndex);
    if (!text("probe-fault-sections").contains("Tension + shear")) {
        return false;
    }
    auto settings = readPlanetView(session);
    settings.flat = true;
    settings.hudVisible = false;
    settings.depthMeters = -3.;
    if (applyPlanetView(session, settings) || readPlanetView(session).layer != Mode::Faults ||
        !session.navigation.camera.orbitalFlatMapEnabled) {
        return false;
    }
    inspector.setVisible(true);
    publish(Mode::Faults, cell);
    if (text("surface-map-here") != "1 m above surface" || text("surface-map-maximum") != "Cut 0/2" ||
        !step(Depth::InnerBoundary, -2., "Cut 2/2")) {
        return false;
    }
    inspector.resizeViewport(800, 600, 1.f);
    auto changed = std::make_shared<simulation::planet::FaultSurvey>(survey);
    changed->traces.front().openingMeters = 1234567.8;
    map.faultSurvey = changed;
    publish(Mode::Faults, cell);
    if (!text("fault-scale").contains("1.2346e+06") || !text("probe-fault-sections").contains("1.2346e+06")) {
        return false;
    }
    if (element("surface-map-scale")->GetScrollWidth() > element("surface-map-scale")->GetClientWidth() + 1.f ||
        element("surface-map-scale")->GetAbsoluteOffset(Rml::BoxArea::Border).y <
            controls->GetAbsoluteOffset(Rml::BoxArea::Border).y + controls->GetBox().GetSize(Rml::BoxArea::Border).y) {
        std::fprintf(stderr, "Single-density 800x600 legend overlaps controls.\n");
        return false;
    }
    publish(Mode::Temperature, cell);
    if (element("probe-faults")->IsVisible(true) || element("fault-legend")->IsVisible(true)) {
        return false;
    }
    auto intact = std::make_shared<simulation::planet::FaultSurvey>();
    intact->tracesByCell.resize(map.grid->totalCellCount);
    map.faultSurvey = std::move(intact);
    publish(Mode::Faults, cell);
    if (!text("fault-scale").contains("No traces") || text("surface-map-maximum") != "Cut 0/0" ||
        !text("probe-fault-sections").contains("No traces in column")) {
        return false;
    }
    map.faultSurvey.reset();
    publish(Mode::Temperature, cell);
    const bool rejected = !button->IsVisible(true) && applyPlanetView(session, settings) &&
                          session.navigation.mapMode == Mode::Temperature && map.volumeDepthMeters == -2.;
    std::printf(
        "[fault-inspector] 800x600, click, two traces, local depth -1 to center, new scale, missing survey %s\n",
        rejected ? "PASS" : "FAIL");
    return rejected;
}

} // namespace derivean::application::test
