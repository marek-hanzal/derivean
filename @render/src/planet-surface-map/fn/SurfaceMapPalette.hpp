#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Display-space gradient shared by the grid and the inspector legend.
[[nodiscard]] inline glm::vec3 surfaceMapColor(double fraction) noexcept {
    constexpr std::array colors{
        glm::vec3{38.0f, 30.0f, 94.0f},   glm::vec3{48.0f, 80.0f, 150.0f},   glm::vec3{21.0f, 144.0f, 160.0f},
        glm::vec3{97.0f, 205.0f, 162.0f}, glm::vec3{255.0f, 231.0f, 127.0f},
    };
    const double position = (std::isfinite(fraction) ? std::clamp(fraction, 0.0, 1.0) : 0.5) * (colors.size() - 1U);
    const auto first = std::min(static_cast<std::size_t>(position), colors.size() - 2U);
    const float weight = static_cast<float>(position - static_cast<double>(first));
    return (colors[first] + weight * (colors[first + 1U] - colors[first])) / 255.0f;
}

} // namespace derivean::render::world
