#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapBuildOptions.hpp"

#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Builds GPU-ready per-column Natural surface albedo+temperature and diagnostic layers directly
// from a committed Voronoi planetary snapshot.
[[nodiscard]] std::shared_ptr<const PlanetSurfaceMap> buildPlanetSurfaceMap(
    const engine::planetRun::Snapshot& snapshot, core::WorkQueue* workQueue = nullptr,
    const PlanetSurfaceMapBuildOptions& buildOptions = {});

} // namespace derivean::render::world
