#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet/schema/PlanetState.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>

namespace derivean::application {

struct PlanetCellMcpContext {
    const simulation::planet::PlanetState& planet;
    std::uint64_t worldRunIdentifier = 1U;
    std::uint64_t snapshotRevision = 1U;
    double depthMeters = 0.0;
    const render::world::PlanetSurfaceMap* surfaceMap{};
};

} // namespace derivean::application
