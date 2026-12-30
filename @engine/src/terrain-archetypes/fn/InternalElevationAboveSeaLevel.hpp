#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

namespace derivean::engine::terrainArchetypes::detail {

// Converts column/query elevation relative to the planet's equal-volume reference sphere into elevation above the
// authoritative global ocean datum [m a.s.l.]. Degrades cleanly to raw elevationMeters on dry worlds (sea level = 0).
[[nodiscard]] inline double computeElevationAboveSeaLevelMeters(const WorldArchetypeContext& worldContext) noexcept {
    return sanitizeFiniteDouble(worldContext.elevationMeters, 0.0) -
           sanitizeFiniteDouble(worldContext.seaLevelReferenceMeters, 0.0);
}

} // namespace derivean::engine::terrainArchetypes::detail
