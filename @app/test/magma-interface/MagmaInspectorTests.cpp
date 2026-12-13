#include "planet-map-inspector/fn/SelectMagmaPath.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "plate-map/PlateFixture.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {
namespace {

using simulation::planet::MagmaPath;

constexpr world::QuantityCount kilogram = world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits);
constexpr world::QuantityCount joule = world::UnsignedCount{1}
                                       << static_cast<unsigned>(world::internalEnergyFractionBits);

MagmaPath sample(std::uint32_t cell, std::uint32_t marker, int extracted, int delivered) {
    return {
        .cellIndex = cell,
        .markerIndex = marker,
        .sourceHeightMeters = -76543.21,
        .outletHeightMeters = 17.5,
        .sourceTemperatureKelvin = 1836.6,
        .hostTemperatureKelvin = 1036.19126,
        .mouthWidthMeters = 1.778596,
        .feederWidthMeters = 0.01734,
        .pressureHeadPascals = 18732625.23,
        .velocityMetersPerSecond = extracted ? 2.846 : 0.,
        .riseMeters = delivered   ? 76560.71
                      : extracted ? 1024.
                                  : 0.,
        .travelSeconds = extracted ? 26898.41 : 0.,
        .transfer = {{extracted * kilogram, extracted * 64 * joule}, {delivered * kilogram, delivered * 16 * joule}}};
}

} // namespace

bool verifyMagmaInspector(const render::device::GraphicsDevice& graphicsDevice) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 800, 600, 1.f) || !inspector.initializePlanetSurfaceInspector() ||
        !inspector.initializePlanetGridControls()) {
        return false;
    }
    inspector.togglePlanetSurfaceInspector();
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.inspector = &inspector;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    inspector.publishPlanetSurfaceOverlay(true, false, false, false, false, false, 0.,
                                          PlanetSessionStage::GenerationInspector, session.launchMode);
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    context->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1.f);
    auto element = [&](const char* name) {
        return context->GetDocument(0)->GetElementById(name);
    };
    auto text = [&](const char* name) {
        return element(name)->GetInnerRML();
    };
    auto& map = session.surfaceMap;
    session.planetState = smallMapFixture().value();
    map = buildPlanetSessionMap(session.planetState, 1, 1, 1).value();
    auto publish = [&](std::size_t cell, bool opened = true) {
        inspector.publishPlanetMap(opened, session.navigation.mapMode, map, cell);
        inspector.publishPlanetGridControls(true, map.grid->panelWidth, map.grid->totalCellCount, false);
        context->Update();
    };
    auto view = readPlanetView(session);
    view.layer = Mode::Magma;
    view.depthMeters = 750.;
    view.flat = true;
    view.hudVisible = false;
    publish(12);
    auto* button = element("overlay-magma");
    if (!button || button->IsVisible(true) || !applyPlanetView(session, view) || map.volumeDepthMeters != 0. ||
        readPlanetView(session).flat) {
        std::fprintf(stderr, "Magma must reject before the first interval\n");
        return false;
    }
    session.planetState = plateFixture();
    map = buildPlanetSessionMap(session.planetState, 2, 1, 2).value();
    if (applyPlanetView(session, view) || readPlanetView(session).layer != Mode::Magma) {
        return false;
    }
    inspector.setVisible(true);
    publish(12);
    if (!text("probe-magma").contains("No magma path") || !text("surface-map-maximum").empty()) {
        return false;
    }
    auto flow = std::make_shared<simulation::planet::MantleFlow>(*map.mantleFlow);
    flow->magmaPaths = {sample(12, 2, 120, 0), sample(12, 3, 13, 7), sample(12, 4, 19, 7), sample(12, 6, 19, 7),
                        sample(13, 7, 9, 0),   sample(14, 8, 0, 0),  sample(15, 9, 34, 34)};
    for (auto& path : flow->magmaPaths) {
        path.direction = map.grid->cellDirections.at(path.cellIndex);
    }
    auto paths = flow->magmaPaths;
    std::ranges::reverse(paths);
    if (ui::selectMagmaPath(paths, 12)->markerIndex != 4 || ui::selectMagmaPath(paths, 1)) {
        return false;
    }
    auto& challenger = paths[3];
    ++challenger.transfer.extracted.mass;
    if (ui::selectMagmaPath(paths, 12)->markerIndex != 6) {
        return false;
    }
    ++paths[5].transfer.delivered.mass;
    if (ui::selectMagmaPath(paths, 12)->markerIndex != 3) {
        return false;
    }
    map.mantleFlow = flow;
    for (unsigned scale : {1U, 2U}) {
        inspector.resizeViewport(800 * scale, 600 * scale, scale);
        publish(12);
        auto* panel = element("probe-magma");
        auto* controls = element("surface-map-panels");
        auto* scroll = element("surface-inspector-scroll");
        if (!element("magma-section")->IsVisible(true) || !text("magma-section").contains("Marker 4") ||
            !text("magma-scale").contains("Peak 34 kg") || !button->IsClassSet("is-active") ||
            !panel->IsVisible(true) || !element("magma-legend")->IsVisible(true) ||
            element("surface-map-ramp")->IsVisible(true) || element("mantle-reading")->IsVisible(true) ||
            element("volume-depth-controls")->IsVisible(true) || text("surface-map-maximum") != "Marker #4" ||
            !text("probe-magma").contains("Partial delivery") ||
            !text("probe-magma").contains(">12</span><span>1104<")) {
            std::fprintf(stderr, "Reading error %s\n", text("probe-magma").c_str());
            return false;
        }
        controls->SetScrollTop(controls->GetScrollHeight());
        scroll->SetScrollTop(0.f);
        context->Update();
        auto center =
            (button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border)) /
            static_cast<float>(scale);
        if (!inspector.processMouseButtonDown(center.x, center.y, 0) ||
            !inspector.processMouseButtonUp(center.x, center.y, 0) ||
            inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::Magma) {
            return false;
        }
        for (const auto* name : {"surface-map-panels", "surface-inspector", "surface-map-scale", "magma-key",
                                 "magma-legend", "magma-section", "probe-magma"}) {
            auto* section = element(name);
            float bottom = section->GetAbsoluteTop() + section->GetBox().GetSize(Rml::BoxArea::Border).y;
            if (section->GetScrollWidth() > section->GetClientWidth() + 1.f ||
                ((section == controls || section == element("surface-inspector")) &&
                 bottom > element("magma-section")->GetAbsoluteTop())) {
                std::fprintf(stderr, "Magma layout %s: %.1f/%.1f, bottom %.1f section %.1f\n", name,
                             section->GetScrollWidth(), section->GetClientWidth(), bottom,
                             element("magma-section")->GetAbsoluteTop());
                return false;
            }
        }
        auto cursor = (scroll->GetAbsoluteOffset() + 0.5f * scroll->GetBox().GetSize()) / static_cast<float>(scale);
        if (!inspector.processPlanetSurfaceHudWheel(cursor.x, cursor.y, -2)) {
            return false;
        }
        context->Update();
        if (scroll->GetScrollHeight() > scroll->GetClientHeight() && !(scroll->GetScrollTop() > 0)) {
            return false;
        }
        const float scrolled = scroll->GetScrollTop();
        publish(12);
        if (scroll->GetScrollTop() != scrolled) {
            return false;
        }
        publish(13);
        if (!text("magma-section").contains("Stopped") || !text("magma-section").contains("Marker 7")) {
            return false;
        }
        if (text("surface-map-here") != "Intrusion" || text("surface-map-maximum") != "Marker #7") {
            return false;
        }
        if (!text("probe-magma").contains("Stop height from R") || !text("probe-magma").contains("-75519.21 m")) {
            return false;
        }
        publish(14);
        if (!text("magma-section").contains("No transfer")) {
            return false;
        }
        if (text("surface-map-here") != "No transfer" || text("surface-map-maximum") != "Marker #8") {
            return false;
        }
        publish(15);
        if (!text("magma-section").contains("Reached outlet")) {
            return false;
        }
        if (text("surface-map-here") != "Reached surface" || text("probe-magma").contains("Stop height")) {
            return false;
        }
        publish(16);
        if (!text("surface-map-maximum").empty() || text("probe-magma").contains("Marker") ||
            text("probe-magma").contains("kg") || !text("surface-map-here").contains("No path")) {
            return false;
        }
        publish(12);
        setPlanetLayer(session, Mode::CellArea);
        publish(12);
        if (panel->IsVisible(true) || element("magma-legend")->IsVisible(true) ||
            element("magma-section")->IsVisible(true) || !element("surface-map-ramp")->IsVisible(true)) {
            return false;
        }
        setPlanetLayer(session, Mode::Magma);
        publish(12);
        publish(12, false);
        if (panel->IsVisible(true) || element("magma-section")->IsVisible(true)) {
            return false;
        }
    }
    std::printf("[magma-inspector] delivery, intrusion, no transport, no path, selection, 1x and 2x PASS\n");
    return true;
}
} // namespace derivean::application::test
