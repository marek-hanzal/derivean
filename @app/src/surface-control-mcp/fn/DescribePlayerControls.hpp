#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

inline void describePlayerControls(nlohmann::json& player, const PlanetSurfaceSessionState& session,
                                   glm::dvec3 groundDirection) {
    using namespace engine::surfaceExplorer;
    const auto& input = session.motion.held;
    player["input"] = {{"forward", input.forward}, {"lateral", input.lateral}, {"vertical", input.vertical}};
    player["controlPending"] = session.steppingPlayer;
    player["flying"] = session.explorer.flying;
    player["radialVelocityMetersPerSecond"] = session.explorer.radialVelocityMetersPerSecond;
    player["walkMetersPerSecond"] = walkMetersPerSecond;
    player["flightMetersPerSecond"] = flightMetersPerSecond;
    player["heightMeters"] = surfacePlayerHeightMeters;
    player["radiusMeters"] = surfacePlayerRadiusMeters;
    const auto coordinates = simulation::sphere::computeGeographicCoordinatesDegrees(
        {groundDirection.x, groundDirection.y, groundDirection.z});
    player["groundCoordinates"] = {{"latitudeDegrees", coordinates.latitudeDegrees},
                                   {"longitudeDegrees", coordinates.longitudeDegrees}};
    const auto column = sampleSurfaceVoxelColumn(*session.terrain, groundDirection);
    player["voxelColumn"] = {{"topLayer", column.topLayer}};
    if (hasSurfaceGap(column)) {
        player["voxelColumn"]["floorLayer"] = column.floorLayer;
        player["voxelColumn"]["ceilingLayer"] = column.ceilingLayer;
    }
}

} // namespace derivean::application
