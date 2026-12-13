#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/vec3.hpp>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::render::world {

// Keep observed extrema intact. The legend and the cells share these display bounds.
[[nodiscard]] inline std::pair<double, double> surfaceMapScaleBounds(engine::camera::OrbitalDiagnosticOverlayMode mode,
                                                                     double minimum, double maximum,
                                                                     double displayResolution = 0.) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    // Two rounded column sums can differ by a few dozen ulps on a uniform
    // mantle. Suppress that contrast only in the display, never in the data.
    constexpr double columnRoundoff = 64. * std::numeric_limits<double>::epsilon();
    const double magnitude = std::max(std::abs(minimum), std::abs(maximum));
    switch (mode) {
    case Mode::PressureAnomaly:
    case Mode::FreeSurface:
    case Mode::MagmaBuoyancy: {
        // Equal magnitudes in either direction must be equally far from neutral.
        const double resolution = mode == Mode::PressureAnomaly ? displayResolution : columnRoundoff;
        if (magnitude <= resolution) {
            return {0., 0.};
        }
        return {-magnitude, magnitude};
    }
    case Mode::MeltFraction:
        return {0.0, 1.0};
    case Mode::SolarIrradiance:
        return {minimum, std::max(1600.0, maximum)};
    case Mode::AdvectedMass:
    case Mode::FlowSpeed:
    case Mode::SolarEnergy:
        // Zero stays at the base of the ramp even when the observed minimum is positive.
        return {0.0, maximum};
    case Mode::NaturalSurface:
    case Mode::CellArea:
    case Mode::CellVolume:
        return {minimum, maximum};
    case Mode::Pressure:
    case Mode::Density:
    case Mode::SilicateVapor:
    case Mode::SurfaceContactTemperature:
    case Mode::SpecificInternalEnergy:
    case Mode::MagmaTemperature:
        if (maximum - minimum <= std::max(columnRoundoff * magnitude, 2. * displayResolution)) {
            const double center = std::midpoint(minimum, maximum);
            return {center, center};
        }
        return {minimum, maximum};
    }
    return {minimum, maximum};
}

[[nodiscard]] inline double constantSurfaceMapFraction(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::SolarEnergy || mode == Mode::FlowSpeed || mode == Mode::AdvectedMass ? 0.0 : 0.5;
}

// Diagnostic display colors shared by the grid and legend. Magma uses the
// observed potential temperature range, with no conversion to surface radiance.
[[nodiscard]] inline const std::array<glm::vec3, 5>& surfaceMapPalette(
    engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    static constexpr std::array areaColors{
        glm::vec3{38.0f, 30.0f, 94.0f},   glm::vec3{48.0f, 80.0f, 150.0f},   glm::vec3{21.0f, 144.0f, 160.0f},
        glm::vec3{97.0f, 205.0f, 162.0f}, glm::vec3{255.0f, 231.0f, 127.0f},
    };
    static constexpr std::array volumeColors{
        glm::vec3{19, 25, 61},   glm::vec3{40, 71, 133},   glm::vec3{52, 126, 186},
        glm::vec3{99, 191, 220}, glm::vec3{224, 249, 255},
    };
    static constexpr std::array solarColors{
        glm::vec3{13, 16, 40},   glm::vec3{103, 44, 121},  glm::vec3{221, 78, 71},
        glm::vec3{255, 170, 53}, glm::vec3{255, 250, 182},
    };
    static constexpr std::array energyColors{
        glm::vec3{11, 16, 43},   glm::vec3{66, 68, 160},   glm::vec3{185, 71, 151},
        glm::vec3{251, 143, 88}, glm::vec3{255, 248, 183},
    };
    static constexpr std::array magmaColors{
        glm::vec3{104, 8, 34},   glm::vec3{193, 34, 23},   glm::vec3{252, 98, 16},
        glm::vec3{255, 187, 53}, glm::vec3{255, 249, 208},
    };
    static constexpr std::array buoyancyColors{
        glm::vec3{48, 86, 155},   glm::vec3{126, 179, 209}, glm::vec3{239, 239, 232},
        glm::vec3{236, 164, 111}, glm::vec3{184, 67, 45},
    };
    static constexpr std::array meltColors{
        glm::vec3{45, 48, 81},   glm::vec3{116, 49, 99},  glm::vec3{203, 61, 70},
        glm::vec3{244, 115, 40}, glm::vec3{255, 207, 82},
    };
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    switch (mode) {
    case Mode::SurfaceContactTemperature:
    case Mode::SpecificInternalEnergy:
    case Mode::MagmaTemperature:
        return magmaColors;
    case Mode::PressureAnomaly:
    case Mode::FreeSurface:
    case Mode::MagmaBuoyancy:
        return buoyancyColors;
    case Mode::MeltFraction:
        return meltColors;
    case Mode::SolarIrradiance:
        return solarColors;
    case Mode::FlowSpeed:
    case Mode::SolarEnergy:
        return energyColors;
    case Mode::SilicateVapor:
    case Mode::Pressure:
    case Mode::CellVolume:
        return volumeColors;
    case Mode::AdvectedMass:
    case Mode::NaturalSurface:
    case Mode::Density:
    case Mode::CellArea:
        return areaColors;
    }
    return areaColors;
}

[[nodiscard]] inline glm::vec3 surfaceMapColor(double fraction,
                                               engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    const auto& colors = surfaceMapPalette(mode);
    const double position = (std::isfinite(fraction) ? std::clamp(fraction, 0.0, 1.0) : 0.5) * (colors.size() - 1U);
    const auto first = std::min(static_cast<std::size_t>(position), colors.size() - 2U);
    const float weight = static_cast<float>(position - static_cast<double>(first));
    return (colors[first] + weight * (colors[first + 1U] - colors[first])) / 255.0f;
}

} // namespace derivean::render::world
