#pragma once

#include <glm/glm.hpp>

#include <array>

namespace derivean::render {

struct CameraInput {
    std::array<double, 3> worldEye{};
    float yaw{};    // radians (0 looks -Z / north, +yaw turns left/counter-clockwise around +Y)
    float pitch{};  // radians (-pi/2..+pi/2)
    float fovDeg{62.0f};
    float aspect{16.0f / 9.0f};
    float nearPlane{0.08f};
};

// Reversed-Z infinite perspective camera with 64 m snapped render origin for jitter-free planetary coordinates.
struct CameraMatrices {
    std::array<double, 3> renderOrigin{};
    glm::vec3 eyeRender{};
    glm::vec3 forward{};
    glm::vec3 right{};
    glm::vec3 up{};
    glm::mat4 view{1.0f};
    glm::mat4 proj{1.0f};
    glm::mat4 viewProj{1.0f};
    glm::mat4 viewProjRotOnly{1.0f};
    glm::mat4 invViewProjRotOnly{1.0f};
    float tanHalfFovY{};
    float aspect{16.0f / 9.0f};
    float nearPlane{0.08f};
};

CameraMatrices buildCameraMatrices(const CameraInput& in, const std::array<double, 3>& currentOrigin);

// Snaps render origin in 64 m steps when the camera moves more than 256 m away from currentOrigin.
std::array<double, 3> updateRenderOrigin(const std::array<double, 3>& worldEye, const std::array<double, 3>& currentOrigin);

} // namespace derivean::render
