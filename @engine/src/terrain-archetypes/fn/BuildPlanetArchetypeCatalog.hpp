#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::terrainArchetypes {

// Builds a planet-wide archetype coverage catalog and up to 6 spatially well-separated representative pins per active
// archetype (including Fallback patches) with bitwise identical 1T == NT execution.
[[nodiscard]] PlanetArchetypeCatalog buildPlanetArchetypeCatalog(
    const simulation::planetColumns::PlanetColumns& columns, const LiveArchetypeEvents& liveEvents = {},
    const ArchetypeDebugSettings& debugSettings = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::terrainArchetypes
