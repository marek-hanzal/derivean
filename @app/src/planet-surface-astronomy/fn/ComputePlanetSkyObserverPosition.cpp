#include "planet-surface-astronomy/fn/ComputePlanetSkyObserverPosition.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

namespace derivean::application {

simulation::math::Vector3Double computePlanetSkyObserverPosition(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    const SurfaceNavigation& navigation, double radiusMeters) noexcept {
    using namespace engine::surfaceExplorer;
    glm::dvec3 position;
    if (navigation.opened && !navigation.camera.orbitalFlatMapEnabled) {
        position = glm::dvec3(engine::camera::computeActiveCameraPosition(navigation.camera)) *
                   (radiusMeters / engine::globe::orbitalGlobeRenderRadius);
    } else {
        const auto view = readSurfaceExplorerView(explorer, radiusMeters, &relief);
        position = surfaceDirectionToWorld(explorer, view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
    }
    return {position.x, position.y, position.z};
}

} // namespace derivean::application
