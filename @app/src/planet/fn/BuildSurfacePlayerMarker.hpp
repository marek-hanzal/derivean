#pragma once

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"

#include <glm/geometric.hpp>

namespace derivean::application {

[[nodiscard]] inline render::world::SurfaceLocationMarker buildSurfacePlayerMarker(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto view = engine::surfaceExplorer::readSurfaceExplorerView(explorer, radiusMeters);
    return render::world::SurfaceLocationMarker{
        .surfaceDirection = engine::surfaceExplorer::surfaceDirectionToWorld(explorer, view.radialUp),
        .tangentHeading =
            engine::surfaceExplorer::surfaceDirectionToWorld(explorer, glm::cross(view.radialUp, view.right)),
    };
}

} // namespace derivean::application
