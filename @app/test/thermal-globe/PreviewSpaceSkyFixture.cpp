#include "thermal-globe/PreviewSpaceSkyFixture.hpp"

#include "camera/fn/CameraOperations.hpp"

#include <glm/geometric.hpp>

namespace derivean::application::test {

render::world::SpaceSkyLayout buildPreviewSpaceSkyLayout() noexcept {
    const engine::camera::CameraState referenceCamera{};
    const glm::vec3 eyePosition = engine::camera::computeActiveCameraPosition(referenceCamera);
    const glm::vec3 towardObserver = glm::normalize(eyePosition);
    const glm::vec3 rightAxis = glm::normalize(glm::cross(glm::vec3{0.0f, 1.0f, 0.0f}, towardObserver));
    const glm::vec3 upAxis = glm::cross(towardObserver, rightAxis);
    // Compose a deterministic sky fixture with directions independent of observer position.
    const glm::vec3 sunDirection = glm::normalize(-0.87f * towardObserver - 0.63f * rightAxis + 0.23f * upAxis);
    const glm::vec3 moonDirection = glm::normalize(-0.85f * towardObserver + 0.61f * rightAxis + 0.32f * upAxis);
    const glm::vec3 galacticNorth = glm::normalize(upAxis + 0.55f * rightAxis + 0.07f * towardObserver);
    const glm::vec3 towardGalacticCenter = -towardObserver + 0.56f * rightAxis;
    const glm::vec3 galacticCenter = glm::normalize(
        towardGalacticCenter - galacticNorth * glm::dot(towardGalacticCenter, galacticNorth));
    const glm::vec3 galacticEast = glm::cross(galacticNorth, galacticCenter);
    const glm::vec3 moonRight = glm::normalize(glm::cross(moonDirection, glm::vec3{0.0f, 1.0f, 0.0f}));
    const glm::vec3 moonUp = glm::cross(moonRight, moonDirection);
    return {
        .sunDirectionAndIrradianceScale = {sunDirection, 1.0f},
        .moonDirectionAndAngularRadius = {moonDirection, 0.030f},
        .moonSunwardDirectionAndIrradianceScale = {sunDirection, 1.0f},
        .moonPrimeMeridianDirectionAndDistanceMeters = {-moonDirection, 0.0f},
        .moonNorthDirectionAndFill = {moonUp, 0.015f},
        .galacticAxisCenter = {galacticCenter, 0.0f},
        .galacticAxisEast = {galacticEast, 0.0f},
        .galacticAxisNorth = {galacticNorth, 0.0f},
    };
}

} // namespace derivean::application::test
