#include "camera/type/Camera.hpp"

#include <glm/gtc/matrix_transform.hpp>

#include <algorithm>
#include <cmath>

namespace derivean::render {

std::array<double, 3> updateRenderOrigin(const std::array<double, 3>& worldEye, const std::array<double, 3>& currentOrigin) {
    const double dx = worldEye[0] - currentOrigin[0];
    const double dy = worldEye[1] - currentOrigin[1];
    const double dz = worldEye[2] - currentOrigin[2];
    if (dx * dx + dy * dy + dz * dz < 256.0 * 256.0) {
        return currentOrigin;
    }
    constexpr double snap = 64.0;
    return {
        std::floor(worldEye[0] / snap) * snap,
        std::floor(worldEye[1] / snap) * snap,
        std::floor(worldEye[2] / snap) * snap,
    };
}

CameraMatrices buildCameraMatrices(const CameraInput& in, const std::array<double, 3>& currentOrigin) {
    CameraMatrices out{};
    out.renderOrigin = updateRenderOrigin(in.worldEye, currentOrigin);
    out.eyeRender = glm::vec3(
        float(in.worldEye[0] - out.renderOrigin[0]),
        float(in.worldEye[1] - out.renderOrigin[1]),
        float(in.worldEye[2] - out.renderOrigin[2]));

    const float cp = std::cos(in.pitch);
    const float sp = std::sin(in.pitch);
    const float cy = std::cos(in.yaw);
    const float sy = std::sin(in.yaw);

    // Right-handed ENU: +X = East, +Y = Up, +Z = South. yaw = 0 faces -Z (North).
    out.forward = glm::normalize(glm::vec3(-sy * cp, sp, -cy * cp));
    out.right = glm::normalize(glm::cross(out.forward, glm::vec3(0.0f, 1.0f, 0.0f)));
    out.up = glm::normalize(glm::cross(out.right, out.forward));

    out.view = glm::lookAt(out.eyeRender, out.eyeRender + out.forward, out.up);

    // Reversed-Z infinite perspective projection (depth = 1 at nearPlane, depth = 0 at infinity).
    const float fovRad = glm::radians(std::clamp(in.fovDeg, 10.0f, 110.0f));
    out.tanHalfFovY = std::tan(fovRad * 0.5f);
    out.aspect = std::max(in.aspect, 0.25f);
    const float f = 1.0f / out.tanHalfFovY;
    const float nearZ = std::max(in.nearPlane, 0.02f);
    out.nearPlane = nearZ;

    out.proj = glm::mat4(0.0f);
    out.proj[0][0] = f / out.aspect;
    out.proj[1][1] = f;
    out.proj[2][2] = 0.0f;
    out.proj[2][3] = -1.0f;
    out.proj[3][2] = nearZ;

    out.viewProj = out.proj * out.view;

    glm::mat4 viewRot = out.view;
    viewRot[3] = glm::vec4(0.0f, 0.0f, 0.0f, 1.0f);
    out.viewProjRotOnly = out.proj * viewRot;
    out.invViewProjRotOnly = glm::inverse(out.viewProjRotOnly);
    return out;
}

} // namespace derivean::render
