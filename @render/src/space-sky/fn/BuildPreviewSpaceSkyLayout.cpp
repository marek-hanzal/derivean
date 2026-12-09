#include "space-sky/fn/BuildPreviewSpaceSkyLayout.hpp"

#include "camera/fn/CameraOperations.hpp"

#include <glm/geometric.hpp>

namespace derivean::render::world {

SpaceSkyLayout buildPreviewSpaceSkyLayout() noexcept {
    const engine::camera::CameraState referenceCamera{};
    const glm::vec3 eye = engine::camera::computeActiveCameraPosition(referenceCamera);
    const glm::vec3 towardObserver = glm::normalize(eye);
    const glm::vec3 right = glm::normalize(glm::cross(glm::vec3{0.0f, 1.0f, 0.0f}, towardObserver));
    const glm::vec3 up = glm::cross(towardObserver, right);
    const float framingDistance = referenceCamera.orbitalDistanceUnits;

    // Fixed display anchors compose the opening view. The camera may orbit without moving the lights or sky.
    const glm::vec3 sunAnchor = framingDistance * (0.13f * towardObserver - 0.63f * right + 0.23f * up);
    const glm::vec3 moonAnchor = framingDistance * (0.15f * towardObserver + 0.61f * right + 0.32f * up);
    const glm::vec3 galacticNorth = glm::normalize(up + 0.55f * right + 0.07f * towardObserver);
    const glm::vec3 towardGalacticCenter = -towardObserver + 0.56f * right;
    const glm::vec3 galacticCenter = glm::normalize(
        towardGalacticCenter - galacticNorth * glm::dot(towardGalacticCenter, galacticNorth));
    const glm::vec3 galacticEast = glm::cross(galacticNorth, galacticCenter);
    return {{sunAnchor, 0.017f}, {moonAnchor, 0.030f}, {galacticCenter, 0.0f}, {galacticEast, 0.0f}, {galacticNorth, 0.0f}};
}

} // namespace derivean::render::world
