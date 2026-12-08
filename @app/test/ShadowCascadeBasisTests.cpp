#include "ShadowCascadeBasisTests.hpp"

#include "shadow/fn/ShadowCascadeBuilder.hpp"

#include <glm/geometric.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

namespace {

glm::vec3 normalizedProjectionRow(const glm::mat4& projection, glm::length_t row) {
    return glm::normalize(glm::vec3{projection[0][row], projection[1][row], projection[2][row]});
}

render::world::ShadowCascadeDrawPlan planShadowCascades(const glm::vec3& sunDirection) {
    return render::world::buildShadowCascadeDrawPlan(
        {0.0f, 4.0f, 0.0f}, sunDirection, 0.0, 0.0,
        glm::vec4{0.0f}, glm::vec4{0.0f}, 6371000.0f, 4.0f, 0U
    );
}

} // namespace

bool verifyShadowCascadeBasis() {
    const auto first = planShadowCascades(shadowBasisBoundaryDirections.front());
    const auto second = planShadowCascades(shadowBasisBoundaryDirections.back());
    constexpr float radiansPerDegree = std::numbers::pi_v<float> / 180.0f;
    float maximumBoundaryTurnDegrees = 0.0f;
    bool boundaryContinuous = first.shadowsActive && second.shadowsActive;
    for (std::size_t cascade = 0; cascade < render::world::kShadowCascadeCount; ++cascade) {
        const auto firstRight = normalizedProjectionRow(first.fragmentUniforms.lightViewProjectionMatrices[cascade], 0);
        const auto secondRight = normalizedProjectionRow(second.fragmentUniforms.lightViewProjectionMatrices[cascade], 0);
        const float turnDegrees = std::atan2(
            glm::length(glm::cross(firstRight, secondRight)), glm::dot(firstRight, secondRight)
        ) / radiansPerDegree;
        boundaryContinuous &= std::isfinite(turnDegrees) && turnDegrees < 0.1f;
        maximumBoundaryTurnDegrees = std::max(maximumBoundaryTurnDegrees, turnDegrees);
    }

    bool azimuthContinuous = true;
    for (const float elevationDegrees : {4.0f, 30.0f, 62.7665f, 80.0f, 89.99f, 90.0f}) {
        const float elevation = elevationDegrees * radiansPerDegree;
        const float horizontal = std::cos(elevation);
        const float vertical = std::sin(elevation);
        std::array<glm::vec3, render::world::kShadowCascadeCount> previousRight{};
        for (int azimuthDegrees = 0; azimuthDegrees <= 360; ++azimuthDegrees) {
            const float azimuth = static_cast<float>(azimuthDegrees) * radiansPerDegree;
            const glm::vec3 sunDirection{horizontal * std::cos(azimuth), vertical, horizontal * std::sin(azimuth)};
            const auto plan = planShadowCascades(sunDirection);
            azimuthContinuous &= plan.shadowsActive;
            for (std::size_t cascade = 0; cascade < render::world::kShadowCascadeCount; ++cascade) {
                const auto& projection = plan.fragmentUniforms.lightViewProjectionMatrices[cascade];
                const glm::vec3 right = normalizedProjectionRow(projection, 0);
                const glm::vec3 up = normalizedProjectionRow(projection, 1);
                const glm::vec3 depth = normalizedProjectionRow(projection, 2);
                azimuthContinuous &= std::abs(glm::dot(right, up)) < 1.0e-5f &&
                    glm::dot(glm::cross(right, up), -depth) > 0.99999f &&
                    glm::dot(-depth, sunDirection) > 0.99999f &&
                    (azimuthDegrees == 0 || glm::dot(previousRight[cascade], right) > std::cos(3.0f * radiansPerDegree));
                previousRight[cascade] = right;
            }
        }
    }

    std::printf(
        "[test-gpu] #306 light basis: boundaryTurn=%.6f degrees | azimuth sweeps %s (%s)\n",
        maximumBoundaryTurnDegrees, azimuthContinuous ? "PASS" : "FAIL",
        boundaryContinuous && azimuthContinuous ? "PASS" : "FAIL"
    );
    return boundaryContinuous && azimuthContinuous;
}

} // namespace derivean::application::test
