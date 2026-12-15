#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/DescribeVoxel.hpp"
#include "mcp/fn/LocalTerrainTools.hpp"

namespace derivean::application {
nlohmann::json queryLocalTerrain(const PlanetControl& planet, bool headless, const nlohmann::json& arguments) {
    auto status = planet.read();
    const auto active = planet.localTerrain();
    const auto* submitted = headless ? nullptr : planet.presented();
    // Camera and lighting edits can share the previous terrain geometry while awaiting submission.
    const bool submittedMatches =
        active && submitted && submitted->status.runIdentity == status.runIdentity && submitted->localTerrain == active;
    const auto* local = headless || submittedMatches ? active.get() : nullptr;
    if (headless && local && local->snapshot) {
        status.snapshot = local->snapshot;
    }
    auto data = submittedMatches ? describePlanetFrame(*submitted, planet.presentedFrameNumber())
                                 : describePlanet(status, planet.view());
    // The submitted inspector measurements describe its retained selection. The query has its own site.
    data.erase("reading");
    data.erase("neighborhoods");
    data.erase("neighborhoodError");
    if (!active) {
        data["localTerrain"] = {{"phase", "inactive"}};
    } else if (headless || (!submittedMatches && active->phase == LocalTerrainPhase::failed)) {
        data["localTerrain"] = describeLocalTerrain(*active);
    } else if (!submittedMatches) {
        data["localTerrain"] = {{"phase", "pending"},
                                {"selectionIdentity", std::to_string(active->selectionIdentity)},
                                {"requestedRevision", std::to_string(active->requestedRevision)}};
    }
    if (const auto coordinate = arguments.find("voxelCoordinates"); coordinate != arguments.end()) {
        const auto* physical = local && local->fullFlight ? local->fullFlight.get() : local;
        data["voxel"] = describeVoxel(physical, {coordinate->at(0), coordinate->at(1), coordinate->at(2)});
    } else {
        describeLocalTerrainRay(data, local, arguments);
    }
    return data;
}
} // namespace derivean::application
