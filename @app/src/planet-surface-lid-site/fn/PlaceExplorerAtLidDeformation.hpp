#pragma once

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <cmath>

namespace derivean::application {

[[nodiscard]] inline bool placeExplorerAtLidDeformation(engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        const engine::surfaceExplorer::SurfaceRelief& relief,
                                                        double radiusMeters, std::size_t contactIndex = 0) {
    using namespace engine::surfaceExplorer;
    if (!relief.regions || contactIndex >= relief.regions->lidDeformations.size()) {
        return false;
    }
    const auto& site = relief.regions->lidDeformations[contactIndex];
    // View either bank from six metres away on the lower side. This distance only positions the camera.
    constexpr double viewingDistanceMeters = 6.0;
    const auto first = glm::normalize(site.up - site.east * (viewingDistanceMeters / radiusMeters));
    const auto second = glm::normalize(site.up + site.east * (viewingDistanceMeters / radiusMeters));
    const double firstGround = readRegionalSurfaceElevationMeters(*relief.regions, first, radiusMeters);
    const double secondGround = readRegionalSurfaceElevationMeters(*relief.regions, second, radiusMeters);
    const bool firstBank = firstGround <= secondGround;
    explorer = relocateSurfaceExplorer(explorer, firstBank ? first : second, radiusMeters);
    const auto view = readSurfaceExplorerView(explorer, radiusMeters, &relief);
    const auto localNorth = glm::normalize(glm::cross(view.radialUp, view.right));
    const auto worldRight = surfaceDirectionToWorld(explorer, view.right);
    const auto worldNorth = surfaceDirectionToWorld(explorer, localNorth);
    const auto towardSeam = firstBank ? site.east : -site.east;
    explorer.yawRadians += std::atan2(glm::dot(towardSeam, worldRight), glm::dot(towardSeam, worldNorth));
    explorer.pitchRadians =
        std::atan2(0.5 * std::abs(secondGround - firstGround) - eyeHeightMeters, viewingDistanceMeters);
    return true;
}

} // namespace derivean::application
