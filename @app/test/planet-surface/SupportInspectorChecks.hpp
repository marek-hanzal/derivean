#pragma once

#include "SupportMapFixture.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/service/BlockStore.hpp"

#include <RmlUi/Core/Core.h>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <format>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
bool verifySupportInspector(ui::DiagnosticHud& inspector, Rml::Context& context,
                            const simulation::planet::PlanetState& initial, const ElementLookup& element,
                            const ClickElement& click) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.inspector = &inspector;
    session.planetState = initial;
    auto& map = session.surfaceMap;
    map = buildPlanetSessionMap(initial, 1, 1, 1).value();
    const auto text = [&](const char* identifier) {
        return element(identifier)->GetInnerRML();
    };
    const auto publish = [&](Mode mode) {
        setPlanetLayer(session, mode);
        inspector.publishPlanetMap(true, session.navigation.mapMode, map, 0);
        context.Update();
        return session.navigation.mapMode == mode;
    };
    const auto select = [&](const char* identifier, Mode mode) {
        return click(identifier) && inspector.consumePendingOrbitalDiagnosticOverlayMode() == mode && publish(mode) &&
               element(identifier)->IsClassSet("is-active") && text("surface-map-scale-title").contains("100 kyr load");
    };
    if (!publish(Mode::Temperature) || !select("overlay-shear-strength", Mode::ShearStrength) ||
        !element("volume-depth-controls")->IsVisible(true) || element("surface-map-ramp")->IsVisible(true) ||
        text("probe-shear-limit") != "No reading" || !text("material-legend").contains("No shear reading") ||
        text("probe-shear-strength") != "No reading" || text("probe-shell-thickness") != "0 km" ||
        !map.shellThickness.values.empty() || !moveVolumeSlice(session, ui::PlanetGridControlAction::Depth::Inward) ||
        !publish(Mode::ShearStrength) || text("probe-shear-limit") != "0 MPa" ||
        text("probe-shear-strength") != "0 MPa" || text("surface-map-here") != "Cell 0 · 0 MPa" ||
        !element("surface-map-ramp")->IsVisible(true) || !select("overlay-shell-thickness", Mode::ShellThickness) ||
        element("volume-depth-controls")->IsVisible(true) || text("surface-map-here") != "Cell 0 · 0 km") {
        std::fprintf(stderr, "Expected no reading above molten silicate and zero within it. Got %s / %s / %s\n",
                     text("probe-shear-strength").c_str(), text("probe-shell-thickness").c_str(),
                     text("surface-map-here").c_str());
        return false;
    }

    session.planetState = cooledSupportFixture(initial);
    map = buildPlanetSessionMap(session.planetState, 2, 1, 2, 750.).value();
    const auto limit = 2.5e6 + map.hydrostatics->selected.pressurePascals / 65.;
    if (!publish(Mode::ShearStrength) || !map.shellThickness.values.empty() ||
        text("probe-shear-limit") != std::format("{:.9g} MPa", limit / 1.e6) ||
        text("surface-map-minimum") != std::format("{:.9g} MPa", map.shearStrength.minimum / 1.e6) ||
        text("surface-map-maximum") != std::format("{:.9g} MPa", map.shearStrength.maximum / 1.e6) ||
        text("probe-shear-strength") != std::format("{:.9g} MPa", map.shearStrength.values.at(0) / 1.e6) ||
        !text("surface-map-here").contains(text("probe-shear-strength"))) {
        return false;
    }
    const auto probe = text("probe-shell-thickness");
    inspector.resizeViewport(1600, 1200, 2.f);
    context.Update();
    auto* controls = element("surface-map-panels");
    controls->SetScrollTop(controls->GetScrollHeight());
    context.Update();
    const auto fits = [&] {
        for (const char* identifier :
             {"overlay-shear-strength", "overlay-shell-thickness", "surface-map-scale", "surface-map-here",
              "probe-shear-limit", "probe-shear-strength", "probe-shell-thickness"}) {
            auto* panel = element(identifier);
            if (panel->GetScrollWidth() > panel->GetClientWidth() + 1.f) {
                std::fprintf(stderr, "Clipped support reading at %s\n", identifier);
                return false;
            }
        }
        return true;
    };
    const bool readable = fits() && select("overlay-shell-thickness", Mode::ShellThickness) && fits() &&
                          text("surface-map-range") == "Full column" && text("probe-shell-thickness") == probe &&
                          probe == std::format("{:.9g} km", map.shellThickness.values.at(0) / 1.e3) &&
                          text("surface-map-minimum") == std::format("{:.9g} km", map.shellThickness.minimum / 1.e3) &&
                          text("surface-map-maximum") == std::format("{:.9g} km", map.shellThickness.maximum / 1.e3) &&
                          text("surface-map-here").contains(probe);
    controls->SetScrollTop(0.f);
    inspector.resizeViewport(2880, 1800, 2.f);
    context.Update();
    if (!readable) {
        std::fprintf(stderr, "Expected shell at cell 0 to match probe %s, got %s\n", probe.c_str(),
                     text("surface-map-here").c_str());
        return false;
    }
    auto view = readPlanetView(session);
    view.hudVisible = false;
    view.depthMeters = map.grid->planetRadiusMeters;
    view.flat = true;
    const auto columns = map.shellThickness.values;
    if (applyPlanetView(session, view) || readPlanetView(session).layer != Mode::ShellThickness ||
        !session.navigation.camera.orbitalFlatMapEnabled || map.shellThickness.values != columns) {
        return false;
    }
    view.layer = Mode::ShearStrength;
    view.flat = false;
    if (applyPlanetView(session, view) || session.navigation.camera.orbitalFlatMapEnabled) {
        return false;
    }
    inspector.setVisible(true);
    const bool metal = publish(Mode::ShearStrength) && text("probe-shear-strength") == "No reading" &&
                       text("probe-shell-thickness") == probe && !element("surface-map-ramp")->IsVisible(true);
    std::printf("[support-inspector] 800x600, active layers, 100 kyr, shell %s, metal and vacuum %s\n", probe.c_str(),
                metal ? "PASS" : "FAIL");
    if (!metal) {
        return false;
    }

    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@app") {
        directory = directory.parent_path();
    }
    directory /= ".out";
    std::filesystem::create_directories(directory);
    const auto path =
        directory / ("support-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    // A one-plane checkpoint exposes an accidental column read even if the same cell stays selected.
    const auto checkReads = [&] {
        auto checkpoint = smallMapFixture();
        if (!checkpoint) {
            return false;
        }
        const auto stored = std::make_shared<world::MaterialInventory>(
            *world::saveInventory(path, *checkpoint->materials->inventory, {}, 1));
        auto archived = render::world::buildPlanetSurfaceMap(checkpoint->grid, 1, 1, 1, {}, stored,
                                                             checkpoint->materials->hydrostaticProfile, 750.);
        const auto show = [&](Mode mode, std::size_t cell) {
            inspector.publishPlanetMap(true, mode, archived, cell);
            context.Update();
            return world::blockResidency(*stored).reads;
        };
        // Keep the published inventory identity but point the top plane past the end of the file.
        const auto& grid = *stored->grid;
        const auto plane = grid.transitionIntervals + static_cast<std::uint32_t>(grid.sphericalRadiiMeters.size() - 3);
        const std::map<world::BlockKey, std::uint64_t> offsets{{{0, plane}, std::filesystem::file_size(path)}};
        const auto broken = std::make_shared<world::BlockStore>(world::archive::CheckpointFile(path), offsets,
                                                                std::vector<std::size_t>{}, 1);
        const auto original = stored->backing;
        const auto interrupted = [&](std::size_t cell) {
            stored->backing = broken;
            show(Mode::Temperature, cell);
            const auto failure = text("probe-shell-thickness");
            stored->backing = original;
            show(Mode::Temperature, 0);
            const auto recovered = text("probe-shell-thickness");
            if (failure != "Read failed" || recovered != "0 km") {
                std::fprintf(stderr, "Expected Read failed at %zu then 0 km at 0, got %s then %s\n", cell,
                             failure.c_str(), recovered.c_str());
                return false;
            }
            return true;
        };
        const auto before = world::blockResidency(*stored).reads;
        if (!interrupted(0) || !interrupted(1)) {
            return false;
        }
        const auto probed = world::blockResidency(*stored).reads;
        if (probed <= before || probed != show(Mode::Temperature, 0) ||
            !render::world::prepareSupportLayer(archived, Mode::ShearStrength) ||
            probed != show(Mode::ShearStrength, 0) ||
            !render::world::prepareSupportLayer(archived, Mode::ShellThickness)) {
            return false;
        }
        const auto loaded = world::blockResidency(*stored).reads;
        const auto after = show(Mode::ShellThickness, 1);
        std::printf("[support-checkpoint] probe %zu reads, bulk %zu, cached %zu, expected 0 cached\n", probed - before,
                    loaded - probed, after - loaded);
        return loaded == after && after == show(Mode::ShellThickness, 2);
    };
    const bool cached = checkReads();
    std::filesystem::remove(path);
    return cached;
}

} // namespace derivean::application::test
