#pragma once

#include <algorithm>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

// Normalizes tangent 3D velocity vectors to unit direction + relative speed in [0, 1] for globe vector arrows.
inline void populateNormalizedVelocityArrows(std::size_t expectedCellCount,
                                             std::span<const glm::vec3> velocitiesMetersPerSecond,
                                             std::vector<glm::vec4>& tangentVectorsAndStrengths) {
    tangentVectorsAndStrengths.assign(expectedCellCount, glm::vec4{0.0f});
    if (expectedCellCount == 0U || velocitiesMetersPerSecond.size() != expectedCellCount) {
        return;
    }

    float maximumSpeed = 0.0f;
    for (const glm::vec3& velocity : velocitiesMetersPerSecond) {
        maximumSpeed = std::max(maximumSpeed, glm::length(velocity));
    }
    if (maximumSpeed <= 1.0e-18f) {
        return;
    }

    for (std::size_t cellIndex = 0U; cellIndex < expectedCellCount; ++cellIndex) {
        const glm::vec3 velocity = velocitiesMetersPerSecond[cellIndex];
        const float speed = glm::length(velocity);
        const float normalizedStrength = speed / maximumSpeed;
        if (normalizedStrength < 0.04f) {
            continue;
        }
        const glm::vec3 unitDirection = velocity / speed;
        tangentVectorsAndStrengths[cellIndex] = glm::vec4{
            unitDirection.x,
            unitDirection.y,
            unitDirection.z,
            std::clamp(normalizedStrength, 0.0f, 1.0f),
        };
    }
}

} // namespace derivean::render::world
