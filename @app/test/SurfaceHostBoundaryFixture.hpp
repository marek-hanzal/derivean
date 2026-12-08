#pragma once

#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <numeric>

namespace derivean::application::test {

// Keep the fixture on the original great circle so small eastward shifts straddle a real SCVT edge.
inline engine::voxel::SurfaceAnchor anchorBeforeEastwardHostBoundary(
    const engine::world::SimulationWorldState& world,
    double metersBeforeBoundary
) {
    const auto& start = world.surfaceAnchor;
    double sameHostDistanceMeters = 0.0;
    double differentHostDistanceMeters = start.planetRadiusMeters;
    for (unsigned iteration = 0; iteration < 40; ++iteration) {
        const double midpointMeters = std::midpoint(sameHostDistanceMeters, differentHostDistanceMeters);
        const auto candidate = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            world.planetGrid, start, midpointMeters, 0.0
        );
        if (candidate.hostingPlanetCellIndex == start.hostingPlanetCellIndex) {
            sameHostDistanceMeters = midpointMeters;
        } else {
            differentHostDistanceMeters = midpointMeters;
        }
    }
    return engine::voxel::advanceSurfaceAnchorByLocalMeters(
        world.planetGrid, start, sameHostDistanceMeters - metersBeforeBoundary, 0.0
    );
}

} // namespace derivean::application::test
