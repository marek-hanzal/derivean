#pragma once

#include "camera/type/CameraRay.hpp"
#include "camera/type/CameraState.hpp"
#include "camera/type/ViewMode.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::camera {

glm::vec3 computeActiveCameraPosition(const CameraState& cameraState, ViewMode viewMode) noexcept;

glm::vec3 computeSurfaceForwardDirection(const CameraState& cameraState) noexcept;

glm::mat4 computeCameraViewMatrix(const CameraState& cameraState, ViewMode viewMode) noexcept;

// Reversed-Z finite perspective matrix (nearPlane maps to depth 1.0, farPlane maps to depth 0.0).
glm::mat4 computeReversedZProjectionMatrix(
    float verticalFieldOfViewRadians,
    float aspectRatio,
    float nearPlaneDistance,
    float farPlaneDistance
) noexcept;

CameraRay computeCameraRayFromNormalizedScreen(
    const CameraState& cameraState,
    ViewMode viewMode,
    float aspectRatio,
    float normalizedScreenX,
    float normalizedScreenY
) noexcept;

// Expresses the same ray in the destination tangent frame, including the displacement between anchor origins.
CameraRay reprojectSurfaceCameraRay(
    const CameraRay& ray,
    const voxel::SurfaceAnchor& sourceAnchor,
    const voxel::SurfaceAnchor& destinationAnchor
) noexcept;

} // namespace derivean::engine::camera
