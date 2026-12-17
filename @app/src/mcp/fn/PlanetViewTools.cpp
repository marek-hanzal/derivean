#include "mcp/fn/PlanetViewTools.hpp"

#include "mcp/fn/DescribePlanetBoundary.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/fn/SelectPlanetSite.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "sphere-bvh/fn/QuerySphereBvh.hpp"

namespace derivean::application {

std::expected<nlohmann::json, std::string> queryPlanet(const PlanetControl& planet, const nlohmann::json& arguments) {
    const auto status = planet.read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto& snapshot = *status.snapshot;
    auto selected = detail::selectSite(planet, snapshot, planet.view(), arguments);
    if (!selected) {
        return std::unexpected(std::move(selected.error()));
    }
    if (arguments.contains("depthMeters")) {
        selected = engine::planetView::selectAtDepth(snapshot, *selected, arguments.at("depthMeters").get<double>());
        if (!selected) {
            return std::unexpected(std::move(selected.error()));
        }
    }

    const auto reading = engine::planetView::inspectPosition(snapshot, selected->positionMeters);
    const auto boundary = engine::planetRun::describeRevision(snapshot);
    nlohmann::json result = describeBoundary(boundary);
    result["initializationVersion"] = snapshot.version;
    result["reading"] = describeReading(reading, &snapshot);

    if (arguments.contains("radiusMeters")) {
        const double radius = arguments.at("radiusMeters").get<double>();
        const auto columns = world::sphereBvh::queryColumnsInSphere(snapshot.sample->matter->surfaceBvh,
                                                                    selected->positionMeters, radius);
        result["sphereColumns"] = columns;
    }
    return result;
}

} // namespace derivean::application
