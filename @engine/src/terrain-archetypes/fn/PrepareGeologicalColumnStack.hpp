#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Hoists up to 16 authoritative stratigraphic horizons, tectonic strike/dip orthonormal basis, and surficial column
// state once per 2D column with zero heap allocations for inner 19^3 Dual Contouring and Band B evaluations.
[[nodiscard]] PreparedGeologicalColumnStack prepareGeologicalColumnStack(
    const WorldArchetypeContext& worldContext,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept;

// Convenience overload extracting WorldArchetypeContext and authoritative ColumnStratigraphyState directly from a
// committed PlanetColumns column slice.
[[nodiscard]] PreparedGeologicalColumnStack prepareGeologicalColumnStackFromPlanetColumn(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    const LiveArchetypeEvents& liveEvents = {}) noexcept;

} // namespace derivean::engine::terrainArchetypes
