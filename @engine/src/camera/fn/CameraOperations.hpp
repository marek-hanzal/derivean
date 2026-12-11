#pragma once

#include "camera/schema/CameraRay.hpp"
#include "camera/schema/CameraState.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::camera {

glm::vec3 computeActiveCameraPosition(const CameraState& cameraState) noexcept;

glm::mat4 computeReversedZProjectionMatrix(float verticalFieldOfViewRadians, float aspectRatio, float nearPlaneDistance,
                                           float farPlaneDistance) noexcept;

CameraRay computeCameraRayFromNormalizedScreen(const CameraState& cameraState, float aspectRatio,
                                               float normalizedScreenX, float normalizedScreenY) noexcept;

glm::mat4 computeCameraViewMatrix(const CameraState& cameraState) noexcept;
} // namespace derivean::engine::camera
