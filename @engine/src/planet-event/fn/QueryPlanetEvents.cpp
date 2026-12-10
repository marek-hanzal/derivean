#include "planet-event/fn/QueryPlanetEvents.hpp"

#include <cmath>

namespace derivean::engine::planetEvent {

std::string_view planetEventKindName(PlanetEventKind kind) noexcept {
    switch (kind) {
    case PlanetEventKind::CrustFracture:
        return "crust_fracture";
    case PlanetEventKind::TerrainMovement:
        return "terrain_movement";
    }
    return {};
}

std::optional<PlanetEventKind> parsePlanetEventKind(std::string_view name) noexcept {
    for (const auto kind : {PlanetEventKind::CrustFracture, PlanetEventKind::TerrainMovement}) {
        if (planetEventKindName(kind) == name) {
            return kind;
        }
    }
    return std::nullopt;
}

std::vector<const PlanetEvent*> queryPlanetEvents(std::span<const PlanetEvent> events, double minimumDisplacementMeters,
                                                  std::optional<PlanetEventKind> kind, bool useSurfaceVoxelStep) {
    std::vector<const PlanetEvent*> matching;
    for (const auto& event : events) {
        if (kind && event.kind != *kind) {
            continue;
        }
        const double magnitude =
            std::abs(useSurfaceVoxelStep ? event.surfaceVoxelStepMeters : event.displacementMeters);
        if (magnitude >= minimumDisplacementMeters) {
            matching.push_back(&event);
        }
    }
    return matching;
}

} // namespace derivean::engine::planetEvent
