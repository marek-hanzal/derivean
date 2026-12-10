#pragma once

#include "planet-event/schema/PlanetEvent.hpp"

#include <vector>

namespace derivean::engine::surfaceExplorer {
struct RegionalSurfaceRelief;
}

namespace derivean::simulation::postImpact {
struct PostImpactPlanetCooling;
}

namespace derivean::engine::planetEvent {

[[nodiscard]] std::vector<PlanetEvent> readRegionalLidEvents(
    const simulation::postImpact::PostImpactPlanetCooling& cooling,
    const surfaceExplorer::RegionalSurfaceRelief& relief, double radiusMeters);

} // namespace derivean::engine::planetEvent
