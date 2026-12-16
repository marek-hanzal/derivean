#pragma once

#include "thermal-globe/schema/PackedGlobeVoronoiTopology.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <memory>

namespace derivean::render::world {

[[nodiscard]] PackedGlobeVoronoiTopology packGlobeVoronoiTopology(
    const derivean::world::voronoiSphere::VoronoiSphereGrid& grid);

// Thread-safe shared cache keyed by VoronoiSphereGrid identity so background map preparation
// packs topology once per subdivision grid and ThermalGlobeStorageBuffers never stalls the UI thread.
[[nodiscard]] std::shared_ptr<const PackedGlobeVoronoiTopology> acquirePackedGlobeVoronoiTopology(
    const std::shared_ptr<const derivean::world::voronoiSphere::VoronoiSphereGrid>& grid);

} // namespace derivean::render::world
