#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/DescribePlanetMotion.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/fn/SelectPlanetSite.hpp"
#include "planet-view/fn/Sphere.hpp"
#include <array>

namespace derivean::application {
namespace {
using nlohmann::json;
namespace inspection = engine::planetView;

json describeSphere(const world::MatterSphereReading& reading, double radiusMeters) {
    auto hits = json::array();
    for (const auto& hit : reading.hits) {
        hits.push_back({{"point", hit.point}, {"positiveVolume", hit.positiveVolume}});
    }
    return {{"radiusMeters", radiusMeters}, {"candidates", reading.candidates}, {"hits", std::move(hits)}};
}
} // namespace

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
    const auto site = detail::selectPlanetSite(arguments, source, view, planet.aspectRatio());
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
