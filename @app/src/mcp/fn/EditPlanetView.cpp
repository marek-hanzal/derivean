#include "mcp/constant/PlanetLayers.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/fn/SelectPlanetSite.hpp"

#include <string>
#include <string_view>
#include <utility>

namespace derivean::application {
namespace {
using nlohmann::json;
namespace inspection = engine::planetView;

PlanetControl::Result editSection(inspection::View& view, const inspection::Source& source, const json& arguments) {
    if (!arguments.value("section", view.section.has_value())) {
        if (arguments.contains("sectionAngleRadians") || arguments.contains("sectionZoom")) {
            return std::unexpected("Enable section before changing its angle or zoom.");
        }
        view.section.reset();
        return {};
    }
    // A fixed XYZ site can lie outside the current cut. A screen pick already lies on its displayed plane.
    if (!view.section || arguments.contains("sectionAngleRadians") || arguments.contains("positionMeters")) {
        const auto angle = view.section ? view.section->angleRadians : 0.0;
        const auto section = inspection::makeSection(source, view, arguments.value("sectionAngleRadians", angle));
        if (!section) {
            return std::unexpected(section.error());
        }
        view.section = *section;
    }
    view.section->zoom = arguments.value("sectionZoom", view.section->zoom);
    return {};
}
} // namespace

PlanetControl::Result editPlanetView(PlanetControl& planet, const nlohmann::json& arguments,
                                     const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    if (planet.playPending()) {
        return std::unexpected("Wait for Play to open the first view before changing the globe.");
    }
    if (planet.localTerrainActive()) {
        return std::unexpected("Return to the globe or cut to edit that view, or use game_set_local_view.");
    }
    if (!snapshot) {
        return std::unexpected("There is no planet available for inspection.");
    }
    // Stage a complete edit on one retained sample. A failed pick, depth or cut cannot leave a partial edit.
    const auto source = planetSource(*snapshot);
    auto view = planet.view();
    view.longitudeRadians = arguments.value("longitudeRadians", view.longitudeRadians);
    view.latitudeRadians = arguments.value("latitudeRadians", view.latitudeRadians);
    view.zoom = arguments.value("zoom", view.zoom);
    view.daylight = arguments.value("daylight", view.daylight);
    if (const auto value = arguments.find("layer"); value != arguments.end() && value->is_string()) {
        const std::string_view requested = value->get_ref<const std::string&>();
        for (const auto& [layer, name] : planetLayers) {
            if (requested == name) {
                view.layer = layer;
            }
        }
    }
    if (arguments.contains("screen") || arguments.contains("positionMeters") || arguments.contains("depthMeters")) {
        auto site = detail::selectPlanetSite(arguments, source, view, planet.aspectRatio());
        if (!site) {
            return std::unexpected(site.error());
        }
        if (arguments.contains("depthMeters")) {
            site = inspection::atDepth(source, *site, arguments.at("depthMeters").get<double>());
            if (!site) {
                return std::unexpected(site.error());
            }
        }
        view.selection = *site;
    }
    if (auto result = editSection(view, source, arguments); !result) {
        return result;
    }
    if (auto result = planet.setView(std::move(view), snapshot); !result) {
        return result;
    }
    if (arguments.contains("inspectorVisible")) {
        planet.showInspector(arguments.at("inspectorVisible").get<bool>());
    }
    return {};
}
} // namespace derivean::application
