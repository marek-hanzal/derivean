#include "camera/fn/CameraOperations.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>

namespace derivean::engine::camera {

glm::vec3 computeSurfaceForwardDirection(const CameraState& cameraState) noexcept {
    const float cosinePitch = std::cos(cameraState.surfacePitchRadians);
    return glm::normalize(glm::vec3{
        std::sin(cameraState.surfaceYawRadians) * cosinePitch,
        std::sin(cameraState.surfacePitchRadians),
        -std::cos(cameraState.surfaceYawRadians) * cosinePitch,
    });
}

glm::vec3 computeActiveCameraPosition(const CameraState& cameraState, ViewMode viewMode) noexcept {
    if (viewMode == ViewMode::SurfaceVoxels) {
        return cameraState.surfacePositionMeters;
    }
    const float cosineElevation = std::cos(cameraState.orbitalElevationRadians);
    return glm::vec3{
        cameraState.orbitalDistanceUnits * cosineElevation * std::cos(cameraState.orbitalAzimuthRadians),
        cameraState.orbitalDistanceUnits * std::sin(cameraState.orbitalElevationRadians),
        cameraState.orbitalDistanceUnits * cosineElevation * std::sin(cameraState.orbitalAzimuthRadians),
    };
}

glm::mat4 computeCameraViewMatrix(const CameraState& cameraState, ViewMode viewMode) noexcept {
    const glm::vec3 eyePosition = computeActiveCameraPosition(cameraState, viewMode);
    if (viewMode == ViewMode::SurfaceVoxels) {
        const glm::vec3 forwardDirection = computeSurfaceForwardDirection(cameraState);
        // Evaluate lookAt in FP64 so eyePosition + forwardDirection retains full angular precision
        // at high flight altitudes (e.g. 1,000..30,000 km where FP32 ULP exceeds 0.06 m, #126).
        const glm::dvec3 eyeDouble{eyePosition.x, eyePosition.y, eyePosition.z};
        const glm::dvec3 forwardDouble{forwardDirection.x, forwardDirection.y, forwardDirection.z};
        return glm::mat4(glm::lookAt(eyeDouble, eyeDouble + forwardDouble, glm::dvec3{0.0, 1.0, 0.0}));
    }
    return glm::lookAt(eyePosition, glm::vec3{0.0f, 0.0f, 0.0f}, glm::vec3{0.0f, 1.0f, 0.0f});
}

glm::mat4 computeReversedZProjectionMatrix(
    float verticalFieldOfViewRadians,
    float aspectRatio,
    float nearPlaneDistance,
    float farPlaneDistance
) noexcept {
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

CameraRay computeCameraRayFromNormalizedScreen(
    const CameraState& cameraState,
    ViewMode viewMode,
    float aspectRatio,
    float normalizedScreenX,
    float normalizedScreenY
) noexcept {
    const glm::vec3 eyePosition = computeActiveCameraPosition(cameraState, viewMode);
    const glm::vec3 forwardDirection = (viewMode == ViewMode::SurfaceVoxels)
        ? computeSurfaceForwardDirection(cameraState)
        : glm::normalize(-eyePosition);

    const glm::vec3 rightDirection = glm::normalize(glm::cross(forwardDirection, glm::vec3{0.0f, 1.0f, 0.0f}));
    const glm::vec3 upDirection = glm::normalize(glm::cross(rightDirection, forwardDirection));

    const float tangentHalfFieldOfView = std::tan(0.5f * cameraState.verticalFieldOfViewRadians);
    const float normalizedDeviceX = normalizedScreenX * 2.0f - 1.0f;
    const float normalizedDeviceY = 1.0f - normalizedScreenY * 2.0f;

    const glm::vec3 rayDirection = glm::normalize(
        forwardDirection +
        rightDirection * (normalizedDeviceX * aspectRatio * tangentHalfFieldOfView) +
        upDirection * (normalizedDeviceY * tangentHalfFieldOfView)
    );
    return CameraRay{eyePosition, rayDirection};
}

CameraRay reprojectSurfaceCameraRay(
    const CameraRay& ray,
    const voxel::SurfaceAnchor& sourceAnchor,
    const voxel::SurfaceAnchor& destinationAnchor
) noexcept {
    using namespace simulation::math;
    const auto toPlanetFrame = [&](const glm::vec3& localVector) {
        return addVectors(
            addVectors(scaleVector(sourceAnchor.eastAxis, localVector.x), scaleVector(sourceAnchor.upAxis, localVector.y)),
            scaleVector(sourceAnchor.northAxis, -localVector.z)
        );
    };
    const auto toDestinationFrame = [&](const Vector3Double& planetVector) {
        return glm::vec3{
            static_cast<float>(computeDotProduct(planetVector, destinationAnchor.eastAxis)),
            static_cast<float>(computeDotProduct(planetVector, destinationAnchor.upAxis)),
            static_cast<float>(-computeDotProduct(planetVector, destinationAnchor.northAxis)),
        };
    };
    const Vector3Double anchorOriginDisplacement = subtractVectors(
        scaleVector(sourceAnchor.upAxis, sourceAnchor.planetRadiusMeters),
        scaleVector(destinationAnchor.upAxis, destinationAnchor.planetRadiusMeters)
    );
    return CameraRay{
        toDestinationFrame(addVectors(anchorOriginDisplacement, toPlanetFrame(ray.origin))),
        toDestinationFrame(normalizeVector(toPlanetFrame(ray.directionUnit))),
    };
}

} // namespace derivean::engine::camera
