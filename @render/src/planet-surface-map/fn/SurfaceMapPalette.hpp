#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] inline glm::vec3 surfaceMapColor(double fraction) noexcept {
    // Display-space sequential palette shared by the map and its legend.
    constexpr std::array colors{
        glm::vec3{55.0f, 68.0f, 158.0f}, glm::vec3{38.0f, 135.0f, 192.0f}, glm::vec3{90.0f, 195.0f, 174.0f},
        glm::vec3{245.0f, 190.0f, 75.0f}, glm::vec3{222.0f, 86.0f, 58.0f},
    };
    const double clampedFraction = std::isfinite(fraction) ? std::clamp(fraction, 0.0, 1.0) : 0.5;
    const double position = clampedFraction * (colors.size() - 1);
    const auto first = std::min(static_cast<std::size_t>(position), colors.size() - 2);
    const float weight = static_cast<float>(position - first);
    return (colors[first] + weight * (colors[first + 1] - colors[first])) / 255.0f;
}

// Perceptually uniform diverging palette (Crameri 2026 `vik`, 9 exact sRGB stops resampled at eighth
// intervals from `vik.txt`, commit `1c09125b`) shared by signed mantle convection maps and legend.
// fraction = 0.0 -> strong cold downwelling, 0.5 -> neutral, 1.0 -> strong hot upwelling.
[[nodiscard]] inline glm::vec3 divergingConvectionColor(double fraction) noexcept {
    constexpr std::array colors{
        glm::vec3{0.0088f, 0.0376f, 0.1528f},
        glm::vec3{0.1724f, 0.2867f, 0.4068f},
        glm::vec3{0.3163f, 0.5041f, 0.6252f},
        glm::vec3{0.6183f, 0.7325f, 0.8024f},
        glm::vec3{0.9664f, 0.9608f, 0.9587f},
        glm::vec3{0.8246f, 0.6922f, 0.6257f},
        glm::vec3{0.6614f, 0.4415f, 0.3374f},
        glm::vec3{0.4216f, 0.2382f, 0.1916f},
        glm::vec3{0.1529f, 0.0138f, 0.0319f},
    };
    const double clampedFraction = std::isfinite(fraction) ? std::clamp(fraction, 0.0, 1.0) : 0.5;
    const double position = clampedFraction * (colors.size() - 1);
    const auto first = std::min(static_cast<std::size_t>(position), colors.size() - 2);
    const float weight = static_cast<float>(position - first);
    return colors[first] + weight * (colors[first + 1] - colors[first]);
}

} // namespace derivean::render::world
