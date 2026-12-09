#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] inline glm::vec3 surfaceTemperatureColor(double fraction) noexcept {
    // Display-space palette shared by the map and its legend.
    constexpr std::array colors{
        glm::vec3{55.0f, 68.0f, 158.0f}, glm::vec3{38.0f, 135.0f, 192.0f}, glm::vec3{90.0f, 195.0f, 174.0f},
        glm::vec3{245.0f, 190.0f, 75.0f}, glm::vec3{222.0f, 86.0f, 58.0f},
    };
    const double position = std::clamp(fraction, 0.0, 1.0) * (colors.size() - 1);
    const auto first = std::min(static_cast<std::size_t>(position), colors.size() - 2);
    const float weight = static_cast<float>(position - first);
    return (colors[first] + weight * (colors[first + 1] - colors[first])) / 255.0f;
}

} // namespace derivean::render::world
