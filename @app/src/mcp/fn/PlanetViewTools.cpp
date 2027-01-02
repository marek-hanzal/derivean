#include "mcp/fn/PlanetViewTools.hpp"

#include "mcp/fn/DescribePlanetBoundary.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/fn/SelectPlanetSite.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include "planet/service/PlanetControl.hpp"
#include <cmath>
#include <nlohmann/json.hpp>
#include <vector>

namespace derivean::application {

std::expected<nlohmann::json, std::string> queryPlanet(const PlanetControl& planet, const nlohmann::json& arguments) {
    const auto status = planet.read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto& snapshot = *status.snapshot;
    // Pin the authoritative relief once across site selection, depth projection, inspection, and reading serialization.
    const auto cachedRelief =
        engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, planet.interactiveWorkQueue());
    static_cast<void>(cachedRelief);
    const engine::surfaceExplorer::SurfaceRelief* const liveSurfaceRelief =
        planet.surfaceActive() ? planet.surfaceState().relief.get() : nullptr;
    auto selected = detail::selectSite(planet, snapshot, planet.view(), arguments, liveSurfaceRelief);
    if (!selected) {
        return std::unexpected(std::move(selected.error()));
    }
    if (arguments.contains("depthMeters") || selected->followsSurfaceDepth) {
        const double targetDepthMeters =
            arguments.contains("depthMeters") ? arguments.at("depthMeters").get<double>() : selected->depthMeters;
        auto reprojected =
            engine::planetView::selectAtDepth(snapshot, *selected, targetDepthMeters, true, liveSurfaceRelief);
        if (reprojected) {
            selected = *reprojected;
        } else if (arguments.contains("depthMeters")) {
            return std::unexpected(std::move(reprojected.error()));
        }
    }

    const auto reading = engine::planetView::inspectPosition(snapshot, selected->positionMeters, true,
                                                             planet.interactiveWorkQueue(), liveSurfaceRelief);
    const auto boundary = engine::planetRun::describeRevision(snapshot);
    nlohmann::json result = describeBoundary(boundary);
    result["initializationVersion"] = snapshot.version;
    result["reading"] = describeReading(reading, &snapshot, liveSurfaceRelief);

    if (arguments.contains("radiusMeters")) {
        const double radius = arguments.at("radiusMeters").get<double>();
        std::vector<std::uint32_t> matchingColumns;
        if (const auto* columns = snapshot.columns(); columns != nullptr && columns->grid) {
            const double radiusSquared = radius * radius;
            const double referenceRadius = columns->parameters.referenceRadiusMeters;
            for (std::uint32_t columnIndex = 0U; columnIndex < columns->columnCount(); ++columnIndex) {
                const double columnRadius = referenceRadius + columns->elevationMeters[columnIndex];
                const core::Vector3Double point =
                    core::scaleVector(columns->grid->cellDirections[columnIndex], columnRadius);
                const core::Vector3Double delta = core::subtractVectors(point, selected->positionMeters);
                if (core::computeDotProduct(delta, delta) <= radiusSquared) {
                    matchingColumns.push_back(columnIndex);
                }
            }
        }
        result["sphereColumns"] = matchingColumns;
    }
    return result;
}

} // namespace derivean::application
