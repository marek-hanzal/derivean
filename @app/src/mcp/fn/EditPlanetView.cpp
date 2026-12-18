#include "mcp/constant/PlanetLayers.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/fn/SelectPlanetSite.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <cmath>

namespace derivean::application {

PlanetControl::Result editPlanetView(PlanetControl& planet, const nlohmann::json& arguments,
                                     const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    if (!snapshot) {
        return std::unexpected("No planet available.");
    }
    if (arguments.empty()) {
        return std::unexpected("Specify at least one view property to update.");
    }
    auto next = planet.view();
    bool sphericalAnglesUpdated = false;
    if (arguments.contains("longitudeRadians")) {
        next.longitudeRadians = arguments.at("longitudeRadians").get<double>();
        sphericalAnglesUpdated = true;
    }
    if (arguments.contains("latitudeRadians")) {
        next.latitudeRadians = arguments.at("latitudeRadians").get<double>();
        sphericalAnglesUpdated = true;
    }
    if (sphericalAnglesUpdated) {
        next = engine::planetView::setViewSphericalAngles(next, next.longitudeRadians, next.latitudeRadians);
    }
    if (arguments.contains("zoom")) {
        const double zoom = arguments.at("zoom").get<double>();
        if (!(zoom > 0.0) || !std::isfinite(zoom)) {
            return std::unexpected("Zoom must be finite and positive.");
        }
        next.zoom = zoom;
    }
    if (arguments.contains("flatMap")) {
        next.flatMap = arguments.at("flatMap").get<bool>();
    }
    if (arguments.contains("showGrid")) {
        next.showGrid = arguments.at("showGrid").get<bool>();
    }
    if (arguments.contains("daylight")) {
        next.daylight = arguments.at("daylight").get<bool>();
    }
    if (arguments.contains("layer")) {
        const auto& name = arguments.at("layer").get_ref<const std::string&>();
        if (const auto parsedLayer = findPlanetLayerByKey(name); parsedLayer) {
            next.layer = *parsedLayer;
        }
    }
    if (arguments.contains("vectorOverlay")) {
        const auto& name = arguments.at("vectorOverlay").get_ref<const std::string&>();
        if (const auto parsedOverlay = findPlanetVectorOverlayByKey(name); parsedOverlay) {
            next.vectorOverlay = *parsedOverlay;
        }
    }
    if (arguments.contains("positionMeters") || arguments.contains("screen")) {
        auto selected = detail::selectSite(planet, *snapshot, next, arguments);
        if (!selected) {
            return std::unexpected(std::move(selected.error()));
        }
        next.selection = *selected;
    }
    if (arguments.contains("depthMeters")) {
        if (!next.selection) {
            return std::unexpected("Select a site before setting depthMeters.");
        }
        auto deep =
            engine::planetView::selectAtDepth(*snapshot, *next.selection, arguments.at("depthMeters").get<double>());
        if (!deep) {
            return std::unexpected(std::move(deep.error()));
        }
        next.selection = *deep;
    }
    if (arguments.contains("inspectorVisible")) {
        planet.showInspector(arguments.at("inspectorVisible").get<bool>());
    }
    return planet.applyView(next);
}

} // namespace derivean::application
