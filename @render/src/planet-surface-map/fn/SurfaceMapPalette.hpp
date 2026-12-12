#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// A whole solar day may illuminate every cell. Zero still denotes darkness.
[[nodiscard]] inline double surfaceMapScaleMinimum(engine::camera::OrbitalDiagnosticOverlayMode mode,
                                                   double minimum) noexcept {
    return mode == engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy ? 0.0 : minimum;
}

[[nodiscard]] inline double constantSurfaceMapFraction(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    return mode == engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy ? 0.0 : 0.5;
}

// Keep equal irradiance the same color across epochs. Expand only if a brighter
// scenario exceeds the display range. This scale never limits the physical input.
// Energy instead spans the actual peak of the displayed interval.
[[nodiscard]] inline double surfaceMapScaleMaximum(engine::camera::OrbitalDiagnosticOverlayMode mode,
                                                   double maximum) noexcept {
    return mode == engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance ? std::max(1600.0, maximum) : maximum;
}

// Display-space gradients shared by the grid and the inspector legend.
[[nodiscard]] inline glm::vec3 surfaceMapColor(double fraction,
                                               engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    constexpr std::array areaColors{
        glm::vec3{38.0f, 30.0f, 94.0f},   glm::vec3{48.0f, 80.0f, 150.0f},   glm::vec3{21.0f, 144.0f, 160.0f},
        glm::vec3{97.0f, 205.0f, 162.0f}, glm::vec3{255.0f, 231.0f, 127.0f},
    };
    constexpr std::array solarColors{
        glm::vec3{13, 16, 40},   glm::vec3{103, 44, 121},  glm::vec3{221, 78, 71},
        glm::vec3{255, 170, 53}, glm::vec3{255, 250, 182},
    };
    constexpr std::array energyColors{
        glm::vec3{11, 16, 43},   glm::vec3{66, 68, 160},   glm::vec3{185, 71, 151},
        glm::vec3{251, 143, 88}, glm::vec3{255, 248, 183},
    };
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto& colors = mode == Mode::SolarIrradiance ? solarColors
                         : mode == Mode::SolarEnergy   ? energyColors
                                                       : areaColors;
    const double position = (std::isfinite(fraction) ? std::clamp(fraction, 0.0, 1.0) : 0.5) * (colors.size() - 1U);
    const auto first = std::min(static_cast<std::size_t>(position), colors.size() - 2U);
    const float weight = static_cast<float>(position - static_cast<double>(first));
    return (colors[first] + weight * (colors[first + 1U] - colors[first])) / 255.0f;
}

} // namespace derivean::render::world
