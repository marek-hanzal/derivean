#pragma once

#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Extracts 6 normalized inward-facing Gribb-Hartmann frustum planes for a [0, 1] Z-depth matrix (compatible with both
// reversed-Z perspective camera matrices and standard [0, 1] orthographic shadow cascade matrices).
// Reference: Gribb & Hartmann (2001), Fast Extraction of Viewing Frustum Planes from the World-View-Projection Matrix.
[[nodiscard]] inline std::array<glm::vec4, 6U> extractNormalizedFrustumPlanesZeroToOneDepth(
    const glm::mat4& viewProjectionMatrix) noexcept {
    // GLM matrices are column-major: row r is (m[0][r], m[1][r], m[2][r], m[3][r]).
    const auto row = [&](int rowIndex) noexcept -> glm::vec4 {
        return glm::vec4{viewProjectionMatrix[0][rowIndex], viewProjectionMatrix[1][rowIndex],
                         viewProjectionMatrix[2][rowIndex], viewProjectionMatrix[3][rowIndex]};
    };
    const glm::vec4 row0 = row(0);
    const glm::vec4 row1 = row(1);
    const glm::vec4 row2 = row(2);
    const glm::vec4 row3 = row(3);

    const auto normalizePlane = [](const glm::vec4& rawPlane) noexcept -> glm::vec4 {
        const float normalLength = glm::length(glm::vec3{rawPlane});
        return normalLength > 1.0e-7f ? (rawPlane / normalLength) : glm::vec4{0.0f, 0.0f, 0.0f, 1.0f};
    };

    // Clip volume satisfies: -w <= x <= w, -w <= y <= w, 0 <= z <= w.
    return std::array<glm::vec4, 6U>{{
        normalizePlane(row3 + row0), // Left   (x + w >= 0)
        normalizePlane(row3 - row0), // Right  (w - x >= 0)
        normalizePlane(row3 + row1), // Bottom (y + w >= 0)
        normalizePlane(row3 - row1), // Top    (w - y >= 0)
        normalizePlane(row2),        // Depth >= 0 (far plane in reversed-Z, near plane in ortho)
        normalizePlane(row3 - row2), // Depth <= w (near plane in reversed-Z, far plane in ortho)
    }};
}

} // namespace derivean::render::gpuMeshlets
