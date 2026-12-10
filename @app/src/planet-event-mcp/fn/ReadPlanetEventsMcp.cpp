#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-event/fn/QueryPlanetEvents.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

nlohmann::json readPlanetEventsMcp(std::span<const engine::planetEvent::PlanetEvent> events, std::uint64_t impactSeed,
                                   std::uint64_t worldRunIdentifier, std::uint64_t snapshotRevision,
                                   const simulation::time::SimulationClock& observedClock,
                                   double minimumDisplacementMeters,
                                   std::optional<engine::planetEvent::PlanetEventKind> kind) {
    using namespace engine::planetEvent;
    auto matches = nlohmann::json::array();
    const auto optionalNumber = [](std::optional<double> value) {
        return value ? nlohmann::json(*value) : nlohmann::json(nullptr);
    };
    for (const auto* event : queryPlanetEvents(events, minimumDisplacementMeters, kind, false)) {
        const auto direction = event->surfaceDirection;
        const auto location =
            simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
        matches.push_back({
            {"id", event->identifier},
            {"kind", planetEventKindName(event->kind)},
            {"title", event->title},
            {"latitudeDegrees", location.latitudeDegrees},
            {"longitudeDegrees", location.longitudeDegrees},
            {"occurredAtSeconds", optionalNumber(event->occurredAtSeconds)},
            {"depthMeters", optionalNumber(event->depthMeters)},
            {"displacementMeters", event->displacementMeters},
            {"surfaceVoxelStepMeters", event->surfaceVoxelStepMeters},
        });
    }
    return {
        {"worldRunIdentifier", worldRunIdentifier},
        {"snapshotRevision", snapshotRevision},
        {"impactSeed", std::to_string(impactSeed)},
        {"observedAtSeconds", simulation::time::toApproximateTotalSeconds(observedClock)},
        {"observedClock",
         {
             {"epochSeconds", observedClock.epochSeconds},
             {"localSeconds", observedClock.localSeconds},
         }},
        {"minimumDisplacementMeters", minimumDisplacementMeters},
        {"events", std::move(matches)},
    };
}

} // namespace derivean::application
