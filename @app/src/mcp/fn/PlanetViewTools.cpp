#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/constant/PlanetLayers.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/DescribePlanetMotion.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "planet-view/fn/Sphere.hpp"
#include <array>

namespace derivean::application {
namespace {
using nlohmann::json;
namespace inspection = engine::planetView;

std::expected<inspection::Selection, std::string> selectSite(const json& arguments, const inspection::Source& source,
                                                             const inspection::View& view, double aspectRatio) {
    if (arguments.contains("positionMeters")) {
        const auto& position = arguments.at("positionMeters");
        return inspection::Selection{{position.at(0), position.at(1), position.at(2)}};
    }
    if (arguments.contains("screen")) {
        const auto& screen = arguments.at("screen");
        return inspection::pick(source, view, aspectRatio, screen.at(0), screen.at(1));
    }
    if (!view.selection) {
        return std::unexpected("Select a site using positionMeters or screen.");
    }
    return *view.selection;
}

json describeSphere(const world::MatterSphereReading& reading, double radiusMeters) {
    auto hits = json::array();
    for (const auto& hit : reading.hits) {
        hits.push_back({{"point", hit.point}, {"positiveVolume", hit.positiveVolume}});
    }
    return {{"radiusMeters", radiusMeters}, {"candidates", reading.candidates}, {"hits", std::move(hits)}};
}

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
    if (arguments.contains("layer")) {
        for (const auto& [layer, name] : planetLayers) {
            if (arguments.at("layer") == name) {
                view.layer = layer;
            }
        }
    }
    if (arguments.contains("screen") || arguments.contains("positionMeters") || arguments.contains("depthMeters")) {
        auto site = selectSite(arguments, source, view, planet.aspectRatio());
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
    if (auto result = planet.setView(view); !result) {
        return result;
    }
    if (arguments.contains("inspectorVisible")) {
        planet.showInspector(arguments.at("inspectorVisible").get<bool>());
    }
    return {};
}

std::expected<nlohmann::json, std::string> queryPlanet(const PlanetControl& planet, const nlohmann::json& arguments) {
    if (planet.localTerrainActive() && !arguments.contains("positionMeters")) {
        return std::unexpected("Use game_query_local for the local viewport, or give a fixed positionMeters.");
    }
    const auto status = planet.read();
    if (!status.snapshot) {
        return std::unexpected("There is no planet available to query.");
    }
    const auto source = planetSource(*status.snapshot);
    const auto view = planet.view();
    const auto site = selectSite(arguments, source, view, planet.aspectRatio());
    if (!site) {
        return std::unexpected(site.error());
    }
    const auto width = arguments.find("halfWidthMeters");
    const auto reading = width == arguments.end()
                             ? inspection::inspect(source, *site)
                             : inspection::inspect(source, *site, std::array{width->get<double>()});
    if (!reading) {
        return std::unexpected(reading.error());
    }
    auto data = describePlanet(status, view);
    data["reading"] = describeReading(*reading);
    if (reading->material) {
        data["lastIntervalWork"] = describeOwnerWork(*status.snapshot, reading->material->point);
    }
    addTrackedMaterial(data, *site, *reading);
    addNeighborhoodReadings(data, *reading);
    if (const auto radius = arguments.find("radiusMeters"); radius != arguments.end()) {
        const auto radiusMeters = radius->get<double>();
        const auto sphere = inspection::inspectMatterSphere(source, reading->positionMeters, radiusMeters);
        if (!sphere) {
            return std::unexpected(sphere.error());
        }
        data["sphere"] = describeSphere(*sphere, radiusMeters);
    }
    return data;
}
} // namespace derivean::application
