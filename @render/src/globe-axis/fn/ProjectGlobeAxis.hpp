#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// The orbit camera uses the rotation axis as its up vector, so the projected axis lies at screen X = 0.
[[nodiscard]] inline glm::vec4 projectGlobeAxis(const glm::mat4& viewProjection, float globeRadius) noexcept {
    constexpr float guideRadiusRatio = 1.16f;
    const auto projectHeight = [&](float polarHeight) {
        const auto clip = viewProjection * glm::vec4{0.0f, polarHeight, 0.0f, 1.0f};
        return clip.y / clip.w;
    };
    const float guideRadius = guideRadiusRatio * globeRadius;
    return {projectHeight(globeRadius), projectHeight(-globeRadius), projectHeight(guideRadius),
            projectHeight(-guideRadius)};
}

} // namespace derivean::render::world
