#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

namespace derivean::render::simulation {

void upsertVisitedRegionHistory(
    SurfaceRegionPersistenceState& persistence,
    const VisitedSurfaceRegionHistory& history,
    double planetRadiusMeters
);

const VisitedSurfaceRegionHistory* findVisitedRegionHistory(
    const SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& anchor,
    double planetRadiusMeters
) noexcept;

} // namespace derivean::render::simulation
