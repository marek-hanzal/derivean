#include "planet-view-mcp/fn/PlanetViewMcp.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"
#include <algorithm>
#include <string_view>

namespace derivean::application {
namespace {
using nlohmann::json;
constexpr auto& inspectorPages = ui::PlanetSurfaceInspectorControls::pageNames;

std::string_view layerName(const ui::OrbitalOverlaySelector& selector) {
    return std::string_view(selector.elementIdentifier).substr(std::string_view("overlay-").size());
}

} // namespace

json planetViewProperties() {
    auto layers = json::array();
    for (const auto& selector : ui::orbitalOverlaySelectors) {
        layers.push_back(layerName(selector));
    }
    return {
        {"projection", {{"type", "string"}, {"enum", {"globe", "flat", "surface"}}}},
        {"mapProjection",
         {{"type", "string"},
          {"enum", {"globe", "flat"}},
          {"description", "Projection remembered on the surface. Requires projection=surface."}}},
        {"layer", {{"type", "string"}, {"enum", std::move(layers)}}},
        {"inspectorPage",
         {{"type", "string"},
          {"enum", inspectorPages},
          {"description", "Select a tab in the windowed generation inspector."}}},
        {"grid", {{"type", "boolean"}}},
        {"probeCellIndex",
         {{"type", {"integer", "null"}},
          {"minimum", 0},
          {"description", "Generation inspector map only. Focus a surface cell or return to the player with null. Read "
                          "back through game_get_state.probedCell.gridCellIndex."}}},
        {"depthMeters",
         {{"type", "number"},
          {"description",
           "Volume, material, mantle and hydrostatic sample depth from the reference surface. Negative above "
           "it, positive toward the center. The outer owner includes the rock/void boundary. "
           "For faults the map stays at the surface. The probe adds local surface height to depthMeters. "
           "For plates, only the probe samples this depth. Use a silicate layer for accepted material velocity. "
           "shear-strength samples this depth. surface-height, relief, magma, lava and shell-thickness are independent "
           "of depth."}}},
        {"hudVisible", {{"type", "boolean"}}}};
}

json describePlanetView(const PlanetView& view) {
    const auto& selectors = ui::orbitalOverlaySelectors;
    const auto layer = std::ranges::find(selectors, view.layer, &ui::OrbitalOverlaySelector::overlayMode);
    const auto* mapProjection = view.flat ? "flat" : "globe";
    json settings{{"projection", view.mapOpen ? mapProjection : "surface"},
                  {"layer", layer == selectors.end() ? std::string_view{} : layerName(*layer)},
                  {"grid", view.grid},
                  {"depthMeters", view.depthMeters},
                  {"hudVisible", view.hudVisible}};
    if (view.inspectorPage) {
        settings["inspectorPage"] = inspectorPages[*view.inspectorPage];
    }
    if (!view.mapOpen) {
        settings["mapProjection"] = mapProjection;
    }
    return settings;
}

McpToolCallOutcome setPlanetViewMcp(PlanetSurfaceSessionState& session, const json& arguments) {
    if (arguments.empty()) {
        return {.errorMessage = "Supply at least one view setting."};
    }
    auto view = readPlanetView(session);
    bool mapSetting = false;
    std::optional<glm::dvec3> probeDirection;
    for (const auto& [key, value] : arguments.items()) {
        if (key == "projection") {
            if (value != "surface" && value != "flat" && value != "globe") {
                return {.errorMessage = "Expected globe, flat or surface."};
            }
            view.mapOpen = value != "surface";
            if (view.mapOpen) {
                view.flat = value == "flat";
            }
        } else if (key == "mapProjection") {
            if (!arguments.contains("projection") || arguments.at("projection") != "surface" ||
                (value != "flat" && value != "globe")) {
                return {.errorMessage = "A remembered globe or flat map requires projection=surface."};
            }
            view.flat = value == "flat";
        } else if (key == "inspectorPage") {
            if (!view.inspectorPage || !value.is_string()) {
                return {.errorMessage = "A page name requires the windowed generation inspector."};
            }
            const auto page = std::ranges::find(inspectorPages, value.get_ref<const std::string&>());
            if (page == inspectorPages.end()) {
                return {.errorMessage = "Unknown inspector page."};
            }
            view.inspectorPage = static_cast<std::size_t>(page - inspectorPages.begin());
        } else if (key == "layer") {
            const auto& selectors = ui::orbitalOverlaySelectors;
            const auto found = std::ranges::find_if(selectors, [&](const auto& selector) {
                return value.is_string() && value.get_ref<const std::string&>() == layerName(selector);
            });
            if (found == selectors.end()) {
                return {.errorMessage = "Unknown map layer. See tools/list."};
            }
            view.layer = found->overlayMode;
            mapSetting = true;
        } else if (key == "probeCellIndex") {
            if (session.launchMode != PlanetLaunchMode::GenerationInspector) {
                return {.errorMessage = "A probe pick requires the generation inspector."};
            }
            if (!value.is_null()) {
                const auto& directions = session.planetState.grid->cellDirections;
                if (!value.is_number_unsigned() || value.get<std::uint64_t>() >= directions.size()) {
                    return {.errorMessage = "Expected a surface cell index in this world."};
                }
                const auto& direction = directions[value.get<std::size_t>()];
                probeDirection = glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
            }
            mapSetting = true;
        } else if (key == "depthMeters" && value.is_number()) {
            view.depthMeters = value.get<double>();
            mapSetting = true;
        } else if (!value.is_boolean()) {
            return {.errorMessage = "Expected a boolean view setting."};
        } else if (key == "hudVisible") {
            view.hudVisible = value.get<bool>();
        } else {
            mapSetting = true;
            if (key == "grid") {
                view.grid = value.get<bool>();
            } else {
                return {.errorMessage = "Unknown view setting."};
            }
        }
    }
    if (mapSetting && !arguments.contains("projection")) {
        view.mapOpen = true;
    }
    if (arguments.contains("probeCellIndex") && !view.mapOpen) {
        return {.errorMessage = "A map probe cannot be selected on the surface."};
    }
    if (const char* error = applyPlanetView(session, view)) {
        return {.errorMessage = error};
    }
    if (arguments.contains("probeCellIndex")) {
        auto& navigation = session.navigation;
        navigation.lastClickPositionPixels.reset();
        navigation.pickedSurfaceDirection = probeDirection;
        const double radiusMeters = session.planetState.grid->planetRadiusMeters;
        const auto direction =
            probeDirection.value_or(engine::surfaceExplorer::surfaceExplorerDirection(session.explorer, radiusMeters));
        centerSurfaceNavigationOn(
            navigation.camera, direction,
            input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight));
        keepGlobeCameraOutsideMoon(navigation.camera, session.planetState.astronomy.moon, radiusMeters);
    }
    return {.structuredContent = describePlanetView(readPlanetView(session))};
}
} // namespace derivean::application
