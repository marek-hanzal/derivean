#include "GpuContractTests.hpp"
#include "lava-map/LavaMapFixture.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyLavaInspector(const render::device::GraphicsDevice& graphicsDevice) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 800, 600, 1.f) || !inspector.initializePlanetSurfaceInspector() ||
        !inspector.initializePlanetGridControls()) {
        return false;
    }
    inspector.togglePlanetSurfaceInspector();
    inspector.publishPlanetSurfaceOverlay(true, false, false, false, false, false, 0.,
                                          PlanetSessionStage::GenerationInspector,
                                          PlanetLaunchMode::GenerationInspector);
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    const auto element = [&](const char* name) {
        return context->GetDocument(0)->GetElementById(name);
    };
    const auto text = [&](const char* name) {
        return element(name)->GetInnerRML();
    };
    auto map = lavaMapFixture();
    const auto publish = [&](std::size_t cell, Mode mode = Mode::Lava, bool opened = true) {
        inspector.publishPlanetMap(opened, mode, map, cell);
        inspector.publishPlanetGridControls(opened, map.grid->panelWidth, map.grid->totalCellCount, false);
        context->Update();
    };
    for (unsigned scale : {1U, 2U}) {
        inspector.resizeViewport(800 * scale, 600 * scale, scale);
        publish(155);
        auto* button = element("overlay-lava");
        const auto probe = text("probe-lava");
        if (!button || !button->IsClassSet("is-active") || !element("probe-lava")->IsVisible(true) ||
            !element("lava-legend")->IsVisible(true) || !element("surface-map-ramp")->IsVisible(true) ||
            element("volume-depth-controls")->IsVisible(true) || element("magma-section")->IsVisible(true) ||
            text("surface-map-here") != "Cell 155 · 32 kg" || text("surface-map-maximum") != "Peak 256 kg" ||
            !text("lava-local").contains("4 pulses · Last interval +18 kg") || !probe.contains("Marker #7 · Ring") ||
            !probe.contains("Marker #6") || probe.contains("Marker #8") || !probe.contains("64 m / 90°") ||
            !probe.contains("+173.5000000°") || !probe.contains("0.25 m³") || !probe.contains("17 J") ||
            !probe.contains("13 J") || !probe.contains("Partial interval")) {
            std::fprintf(stderr, "[lava-inspector] Wrong cell, interval or station reading: %s\n", probe.c_str());
            return false;
        }
        auto* controls = element("surface-map-panels");
        controls->SetScrollTop(controls->GetScrollHeight());
        context->Update();
        const auto center =
            (button->GetAbsoluteOffset(Rml::BoxArea::Border) + .5f * button->GetBox().GetSize(Rml::BoxArea::Border)) /
            static_cast<float>(scale);
        if (!inspector.processMouseButtonDown(center.x, center.y, 0) ||
            !inspector.processMouseButtonUp(center.x, center.y, 0) ||
            inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::Lava) {
            std::fprintf(stderr, "[lava-inspector] Layer button not clickable at %ux\n", scale);
            return false;
        }
        for (const auto* name :
             {"surface-map-panels", "surface-inspector", "surface-map-scale", "lava-legend", "probe-lava"}) {
            auto* section = element(name);
            const auto bottom = section->GetAbsoluteTop() + section->GetBox().GetSize(Rml::BoxArea::Border).y;
            if (section->GetScrollWidth() > section->GetClientWidth() + 1.f ||
                ((section == controls || section == element("surface-inspector")) &&
                 bottom > element("surface-map-scale")->GetAbsoluteTop())) {
                std::fprintf(stderr, "[lava-inspector] Layout overflow in %s at %ux\n", name, scale);
                return false;
            }
        }
        publish(144);
        if (!text("probe-lava").contains("17 pulses") || text("probe-lava").contains("Cooled pulse") ||
            !text("lava-local").contains("Last interval +0 kg")) {
            return false;
        }
        publish(6);
        if (!text("probe-lava").contains("No solidified lava") || text("surface-map-here") != "Cell 6 · 0 kg") {
            return false;
        }
        publish(155, Mode::Magma);
        if (element("probe-lava")->IsVisible(true) || element("lava-legend")->IsVisible(true) ||
            !element("magma-legend")->IsVisible(true)) {
            return false;
        }
    }

    // The local reading must refresh for changes to either immutable owner at an unchanged cell.
    publish(155);
    auto quiet = std::make_shared<simulation::planet::MantleFlow>(*map.mantleFlow);
    quiet->lavaPulses.clear();
    quiet->closedIntervalInputCounts.push_back(1);
    map.mantleFlow = quiet;
    publish(155);
    if (!text("probe-lava").contains("Closed interval") || text("probe-lava").contains("Cooled pulse") ||
        !text("lava-local").contains("4 pulses · Last interval +0 kg")) {
        return false;
    }
    auto empty = std::make_shared<world::MaterialInventory>(*map.inventory);
    empty->magma.lava.clear();
    map.inventory = empty;
    publish(155);
    if (!text("lava-local").contains("No lava deposits yet") || element("surface-map-ramp")->IsVisible(true) ||
        !text("surface-map-maximum").empty()) {
        return false;
    }
    publish(155, Mode::Lava, false);
    if (element("probe-lava")->IsVisible(true) || element("lava-legend")->IsVisible(true)) {
        return false;
    }
    map.mantleFlow.reset();
    publish(155, Mode::NaturalSurface);
    if (element("overlay-lava")->IsVisible(true)) {
        return false;
    }
    std::printf("[lava-inspector] Cell totals, station, heat, visibility, refresh and controls at 1x and 2x PASS\n");
    return true;
}

} // namespace derivean::application::test
