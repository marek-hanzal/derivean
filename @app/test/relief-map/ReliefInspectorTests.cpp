#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "plate-map/PlateFixture.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyThrustSection(const render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& inspector,
                         Rml::Context& context, unsigned scale);

namespace {

bool hasReading(const Rml::Element& panel, const char* label, const char* value) {
    for (int index = 0; index < panel.GetNumChildren(); ++index) {
        const auto* row = panel.GetChild(index);
        if (row->GetNumChildren() == 2 && row->GetChild(0)->GetInnerRML() == label) {
            return row->GetChild(1)->GetInnerRML() == value;
        }
    }
    return false;
}

bool verifyControls(ui::DiagnosticHud& inspector, Rml::Context& context, float density) {
    auto* document = context.GetDocument(0);
    auto* controls = document->GetElementById("surface-map-panels");
    const auto top = document->GetElementById("surface-map-scale")->GetAbsoluteTop();
    for (const auto* name : {"surface-map-panels", "surface-inspector", "surface-map-scale", "relief-legend",
                             "relief-profile", "relief-change", "relief-neighbors"}) {
        auto* panel = document->GetElementById(name);
        const auto bottom =
            panel->GetAbsoluteOffset(Rml::BoxArea::Border).y + panel->GetBox().GetSize(Rml::BoxArea::Border).y;
        if (panel->GetScrollWidth() > panel->GetClientWidth() + 1.f ||
            ((panel == controls || panel == document->GetElementById("surface-inspector")) && bottom > top)) {
            std::fprintf(stderr, "Relief layout %s: width %.1f/%.1f bottom %.1f, scale top %.1f\n", name,
                         panel->GetScrollWidth(), panel->GetClientWidth(), bottom, top);
            return false;
        }
    }
    auto* selected = document->GetElementById("relief-here");
    auto* key = document->GetElementById("relief-scale");
    if (selected->GetAbsoluteTop() + selected->GetClientHeight() > key->GetAbsoluteTop() + 1.f) {
        std::fprintf(stderr, "Relief legend merges the selected reading with the scale.\n");
        return false;
    }
    // Exercise every visible layer with the longest list, including the first and last rows.
    for (const auto& selector : ui::orbitalOverlaySelectors) {
        auto* button = document->GetElementById(selector.elementIdentifier);
        if (!button->IsVisible(true)) {
            std::fprintf(stderr, "Hidden layer %s\n", selector.elementIdentifier);
            return false;
        }
        const float delta = button->GetAbsoluteTop() - controls->GetAbsoluteTop() - 0.5f * controls->GetClientHeight();
        controls->SetScrollTop(controls->GetScrollTop() + delta);
        context.Update();
        const auto center =
            (button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border)) /
            density;
        if (!inspector.processMouseButtonDown(center.x, center.y, 0) ||
            !inspector.processMouseButtonUp(center.x, center.y, 0) ||
            inspector.consumePendingOrbitalDiagnosticOverlayMode() != selector.overlayMode ||
            button->GetScrollWidth() > button->GetClientWidth() + 1.f ||
            button->GetClientHeight() > document->GetElementById("overlay-natural-surface")->GetClientHeight() + 1.f) {
            std::fprintf(stderr, "Layer %s unreachable or clipped at %.1f,%.1f with %.1fx scale, height %.1f vs %.1f\n",
                         selector.elementIdentifier, center.x, center.y, density, button->GetClientHeight(),
                         document->GetElementById("overlay-natural-surface")->GetClientHeight());
            return false;
        }
    }
    return true;
}
} // namespace

bool verifyReliefInspector(const render::device::GraphicsDevice& graphicsDevice,
                           const simulation::planet::PlanetState& initial,
                           const simulation::planet::PlanetState& moved) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 800, 600, 1.f) || !inspector.initializePlanetSurfaceInspector() ||
        !inspector.initializePlanetGridControls()) {
        return false;
    }
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.inspector = &inspector;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    inspector.togglePlanetSurfaceInspector();
    inspector.publishPlanetSurfaceOverlay(true, false, false, false, false, false, 0.,
                                          PlanetSessionStage::GenerationInspector, session.launchMode);
    auto& map = session.surfaceMap;
    session.planetState = initial;
    map = buildPlanetSessionMap(initial, 1, 1, 1).value();
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    context->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1.f);
    const auto element = [&](const char* name) {
        return context->GetDocument(0)->GetElementById(name);
    };
    const auto text = [&](const char* name) {
        return element(name)->GetInnerRML();
    };
    const auto publish = [&](std::size_t cell) {
        inspector.publishPlanetMap(true, session.navigation.mapMode, map, cell, false, session.planetState.materials);
        inspector.publishPlanetGridControls(true, map.grid->panelWidth, map.grid->totalCellCount, false);
        context->Update();
    };
    auto view = readPlanetView(session);
    view.layer = Mode::Relief;
    view.hudVisible = false;
    view.depthMeters = 750.;
    view.flat = true;
    if (applyPlanetView(session, view) || readPlanetView(session).layer != Mode::Relief ||
        !session.navigation.camera.orbitalFlatMapEnabled) {
        return false;
    }
    inspector.setVisible(true);
    publish(samplePlateCell);
    if (!element("overlay-relief")->IsVisible(true) || !element("overlay-relief")->IsClassSet("is-active") ||
        !element("probe-relief")->IsVisible(true) || element("volume-depth-controls")->IsVisible(true) ||
        element("relief-thrust")->IsVisible(true) || !text("relief-legend").contains("Motion unavailable") ||
        !text("relief-change").contains("No transfer") || !text("relief-profile").contains("99546.875 m") ||
        text("relief-neighbors").contains("Slip")) {
        std::fprintf(stderr, "Year zero profile: %s %s\n", text("relief-legend").c_str(),
                     text("relief-profile").c_str());
        return false;
    }
    session.planetState = moved;
    map = buildPlanetSessionMap(moved, 2, 1, 2, 750., Mode::Relief).value();
    const auto& survey = *map.mantleFlow->plateSurvey;
    const auto adjacent = survey.interfaces[survey.columns[samplePlateCell].interfaces[3]].edge.second;
    for (const unsigned scale : {1U, 2U}) {
        inspector.resizeViewport(800 * scale, 600 * scale, static_cast<float>(scale));
        publish(samplePlateCell);
        const auto profile = text("relief-profile");
        const auto change = text("relief-change");
        const auto neighbors = text("relief-neighbors");
        if (!text("relief-legend").contains("Base ±2.25 m") || !text("relief-legend").contains("Arrow peak") ||
            !profile.contains("+12.5 m") || !profile.contains("-2.25 m") || !profile.contains("99561.625 m") ||
            !text("relief-here").contains("Base -2.25 m · Thickening +14.75 m") || !profile.contains("+14.75 m") ||
            !profile.contains("Upper density") || !profile.contains("Lower density") || !profile.contains("kg/m³") ||
            !profile.contains(" Pa") || !change.contains("16 s") || !change.contains("+1024 kg") ||
            !hasReading(*element("relief-change"), "Total support", "-3.75 m") ||
            !hasReading(*element("relief-change"), "Upper support", "+1.125 m") || !change.contains("-512 kg") ||
            !neighbors.contains("-1024") || !neighbors.contains("+512") || !neighbors.contains("+2e-09") ||
            !neighbors.contains("-1e-09")) {
            std::fprintf(stderr, "Relief readings at 95: %s %s %s\n", profile.c_str(), change.c_str(),
                         neighbors.c_str());
            return false;
        }
        if (!verifyThrustSection(graphicsDevice, inspector, *context, scale) ||
            !verifyControls(inspector, *context, static_cast<float>(scale))) {
            return false;
        }
        publish(adjacent);
        if (element("relief-thrust")->IsVisible(true) || !text("relief-thrust").empty() ||
            !hasReading(*element("relief-change"), "Total support", "0 m") ||
            !hasReading(*element("relief-change"), "Upper support", "0 m") ||
            !text("relief-change").contains("-1024 kg") || !text("relief-change").contains("+512 kg") ||
            !text("relief-neighbors").contains("+2e-09") || !text("relief-neighbors").contains("-1e-09")) {
            std::fprintf(stderr, "Transfer or relative motion reversed on the opposite side.\n");
            return false;
        }
    }
    setPlanetLayer(session, Mode::SurfaceHeight);
    publish(samplePlateCell);
    if (element("probe-relief")->IsVisible(true) || element("relief-legend")->IsVisible(true)) {
        return false;
    }
    auto malformed = std::make_shared<world::MaterialInventory>(*map.inventory);
    malformed->basalDisplacementsMeters.pop_back();
    map.inventory = malformed;
    view.flat = false;
    view.depthMeters = 1000.;
    const bool rejected = applyPlanetView(session, view) && readPlanetView(session).layer == Mode::SurfaceHeight &&
                          readPlanetView(session).flat && map.volumeDepthMeters == 750.;
    std::printf("[relief-inspector] initial, seam, thrust sections at 800x600, 1x and 2x, invalid view %s\n",
                rejected ? "PASS" : "FAIL");
    return rejected;
}

} // namespace derivean::application::test
