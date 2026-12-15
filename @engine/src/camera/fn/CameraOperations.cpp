#include "camera/fn/CameraOperations.hpp"

#include "camera/fn/OrbitalOrientationOperations.hpp"

#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::camera {

glm::vec3 computeActiveCameraPosition(const CameraState& cameraState) noexcept {
    const OrbitalBasis basis = computeOrbitalBasis(cameraState.orbitalOrientation);
    const double distance = static_cast<double>(cameraState.orbitalDistanceUnits);
    return glm::vec3{
        static_cast<float>(basis.backDirection.x * distance),
        static_cast<float>(basis.backDirection.y * distance),
        static_cast<float>(basis.backDirection.z * distance),
    };
}

glm::mat4 computeCameraViewMatrix(const CameraState& cameraState) noexcept {
    const OrbitalBasis basis = computeOrbitalBasis(cameraState.orbitalOrientation);
    glm::mat4 viewMatrix(1.0f);
    viewMatrix[0][0] = static_cast<float>(basis.rightDirection.x);
    viewMatrix[1][0] = static_cast<float>(basis.rightDirection.y);
    viewMatrix[2][0] = static_cast<float>(basis.rightDirection.z);
    viewMatrix[0][1] = static_cast<float>(basis.upDirection.x);
    viewMatrix[1][1] = static_cast<float>(basis.upDirection.y);
    viewMatrix[2][1] = static_cast<float>(basis.upDirection.z);
    viewMatrix[0][2] = static_cast<float>(basis.backDirection.x);
    viewMatrix[1][2] = static_cast<float>(basis.backDirection.y);
    viewMatrix[2][2] = static_cast<float>(basis.backDirection.z);
    viewMatrix[3][2] = -cameraState.orbitalDistanceUnits;
    return viewMatrix;
}

glm::mat4 computeReversedZProjectionMatrix(float verticalFieldOfViewRadians, float aspectRatio, float nearPlaneDistance,
                                           float farPlaneDistance) noexcept {
    const float focalLength = 1.0f / std::tan(0.5f * verticalFieldOfViewRadians);
    const float rangeDivisor = farPlaneDistance - nearPlaneDistance;

    glm::mat4 projectionMatrix(0.0f);
    projectionMatrix[0][0] = focalLength / aspectRatio;
    projectionMatrix[1][1] = focalLength;
    projectionMatrix[2][2] = nearPlaneDistance / rangeDivisor;
    projectionMatrix[2][3] = -1.0f;
    projectionMatrix[3][2] = (farPlaneDistance * nearPlaneDistance) / rangeDivisor;
    return projectionMatrix;
}

CameraRay computeCameraRayFromNormalizedScreen(const CameraState& cameraState, float aspectRatio,
                                               float normalizedScreenX, float normalizedScreenY) noexcept {
    const OrbitalBasis basis = computeOrbitalBasis(cameraState.orbitalOrientation);
    const glm::vec3 rightDirection = glm::vec3(basis.rightDirection);
    const glm::vec3 upDirection = glm::vec3(basis.upDirection);
    const glm::vec3 backDirection = glm::vec3(basis.backDirection);
    const glm::vec3 eyePosition = backDirection * cameraState.orbitalDistanceUnits;
    const glm::vec3 forwardDirection = -backDirection;

    const float tangentHalfFieldOfView = std::tan(0.5f * cameraState.verticalFieldOfViewRadians);
    const float normalizedDeviceX = normalizedScreenX * 2.0f - 1.0f;
    const float normalizedDeviceY = 1.0f - normalizedScreenY * 2.0f;

    const glm::vec3 rayDirection =
        glm::normalize(forwardDirection + rightDirection * (normalizedDeviceX * aspectRatio * tangentHalfFieldOfView) +
                       upDirection * (normalizedDeviceY * tangentHalfFieldOfView));
    return CameraRay{eyePosition, rayDirection};
}

} // namespace derivean::engine::camera
