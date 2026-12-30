#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Populates up to 16 authoritative vertical stratigraphic horizons (using genuine >= 3-unit deep-time stratigraphy
// when available, or conserved cyclic multi-horizon partitioning from column constituent thicknesses otherwise).
[[nodiscard]] SharedColumnHorizonProfile prepareColumnHorizonProfile(
    const WorldArchetypeContext& worldContext,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept;

// Hoists tectonic strike/dip orthonormal basis, sorted constant planetary axes, and surficial column state bound to a
// caller-owned or deduplicated SharedColumnHorizonProfile with zero heap allocations.
[[nodiscard]] PreparedGeologicalColumnStack prepareGeologicalColumnStackWithHorizons(
    const WorldArchetypeContext& worldContext, const SharedColumnHorizonProfile* sharedHorizonProfile) noexcept;

// Self-contained convenience helper building both the horizon profile and column stack on the stack.
[[nodiscard]] OwnedGeologicalColumnStack prepareGeologicalColumnStack(
    const WorldArchetypeContext& worldContext,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept;

// Convenience overload extracting WorldArchetypeContext and authoritative ColumnStratigraphyState directly from a
// committed PlanetColumns column slice.
[[nodiscard]] OwnedGeologicalColumnStack prepareGeologicalColumnStackFromPlanetColumn(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    const LiveArchetypeEvents& liveEvents = {}) noexcept;

} // namespace derivean::engine::terrainArchetypes
