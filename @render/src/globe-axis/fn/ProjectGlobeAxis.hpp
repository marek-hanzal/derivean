#pragma once

#include <cmath>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct ProjectedGlobeAxis {
    glm::vec4 northPoleAndGuide{0.0f};
    glm::vec4 southPoleAndGuide{0.0f};
};

// Projects the planet's spin axis endpoints (+/-R and +/-1.16 R along +Y) into 2D clip space
// for arbitrary 360-degree trackball camera orientations.
[[nodiscard]] inline ProjectedGlobeAxis projectGlobeAxis(const glm::mat4& viewProjection, float globeRadius) noexcept {
    constexpr float guideRadiusRatio = 1.16f;
    const auto projectPoint = [&](float polarHeight) noexcept -> glm::vec2 {
        const auto clip = viewProjection * glm::vec4{0.0f, polarHeight, 0.0f, 1.0f};
        const float inverseW = std::abs(clip.w) > 1.0e-5f ? (1.0f / clip.w) : 0.0f;
        return {clip.x * inverseW, clip.y * inverseW};
    };
    const float guideRadius = guideRadiusRatio * globeRadius;
    const glm::vec2 northPole = projectPoint(globeRadius);
    const glm::vec2 northGuide = projectPoint(guideRadius);
    const glm::vec2 southPole = projectPoint(-globeRadius);
    const glm::vec2 southGuide = projectPoint(-guideRadius);
    return ProjectedGlobeAxis{
        .northPoleAndGuide = {northPole.x, northPole.y, northGuide.x, northGuide.y},
        .southPoleAndGuide = {southPole.x, southPole.y, southGuide.x, southGuide.y},
    };
}

} // namespace derivean::render::world
