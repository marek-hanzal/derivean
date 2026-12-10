#pragma once

#include "sphere/type/VoronoiSphereGrid.hpp"
#include "thermal-globe/schema/PackedGlobeVoronoiTopology.hpp"

namespace derivean::render::world {

// Packs an authoritative VoronoiSphereGrid into aligned GPU read-only storage records.
// Synchronizes per-cell neighbor slots with per-cell incident edge indices so fragment bisector
// evaluation indexes both neighbor centers and undirected edge overlays in O(1).
[[nodiscard]] PackedGlobeVoronoiTopology packGlobeVoronoiTopology(
    const simulation::sphere::VoronoiSphereGrid& grid
);

} // namespace derivean::render::world
