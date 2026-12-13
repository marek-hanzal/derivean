#pragma once

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "material-slice/fn/IntersectMaterialSurface.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

namespace derivean::application {

[[nodiscard]] inline std::optional<glm::dvec3> pickMapDestination(const engine::camera::CameraState& camera,
                                                                  glm::vec2 normalizedPointer, float aspectRatio,
                                                                  const world::MaterialInventory* inventory) {
    if (camera.orbitalFlatMapEnabled || !inventory || inventory->surfaceDisplacementsMeters.empty()) {
        return engine::surfaceExplorer::pickSurfaceDestination(camera, normalizedPointer, aspectRatio);
    }
    if (!inventory->grid) {
        return {};
    }
    const auto ray = engine::camera::computeCameraRayFromNormalizedScreen(camera, aspectRatio, normalizedPointer.x,
                                                                          normalizedPointer.y);
    const double metersPerUnit = inventory->grid->planetRadiusMeters / engine::globe::orbitalGlobeRenderRadius;
    const auto origin = glm::dvec3(ray.origin) * metersPerUnit;
    const auto direction = ray.directionUnit;
    const auto hit = engine::intersectMaterialSurface(*inventory, {origin.x, origin.y, origin.z},
                                                      {direction.x, direction.y, direction.z});
    if (!hit) {
        return {};
    }
    return glm::dvec3{hit->coordinateX, hit->coordinateY, hit->coordinateZ};
}

} // namespace derivean::application
