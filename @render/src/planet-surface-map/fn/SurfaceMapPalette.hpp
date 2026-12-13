#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-material/constant/InitialEnergy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/vec3.hpp>
#include <numeric>
#include <span>
#include <utility>

namespace derivean::render::world {

// Keep observed extrema intact. The legend and the cells share these display bounds.
[[nodiscard]] inline std::pair<double, double> surfaceMapScaleBounds(engine::camera::OrbitalDiagnosticOverlayMode mode,
                                                                     double minimum, double maximum) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    switch (mode) {
    case Mode::SolarIrradiance:
        return {minimum, std::max(1600.0, maximum)};
    case Mode::Lava:
    case Mode::Magma:
    case Mode::SolarEnergy:
        // Zero stays at the base of the ramp even when the observed minimum is positive.
        return {0.0, maximum};
    case Mode::Relief:
    case Mode::SurfaceHeight:
    case Mode::MantleFlow:
    case Mode::MixingHeat: {
        const double extent = std::max(std::abs(minimum), std::abs(maximum));
        return {-extent, extent};
    }
    case Mode::EnergyDeviation: {
        // Preserve the initial scale until cooling or heating exceeds it. Keep zero at the neutral swatch.
        const double initialLimit = simulation::planet::maximumEnergyDeviationJoulesPerKilogram;
        const double extent = std::max({initialLimit, std::abs(minimum), std::abs(maximum)});
        return {-extent, extent};
    }
    case Mode::Temperature: {
        // Resolve tens of kelvin at mantle temperatures. A minimum display span prevents a uniform
        // slice from magnifying floating point noise into an apparent temperature pattern.
        const double center = std::midpoint(minimum, maximum);
        return {std::max(0., std::min(minimum, center - 5.)), std::max(maximum, center + 5.)};
    }
    case Mode::MeltFraction:
        return {0., 1.};
    case Mode::ShearStrength:
    case Mode::ShellThickness:
        // Stretch even narrow spatial ranges, but do not amplify variation below the nine-digit legend precision.
        if (maximum - minimum <= 1.e-8 * maximum) {
            const double center = std::midpoint(minimum, maximum);
            return {center, center};
        }
        return {minimum, maximum};
    // Shared display scales across depths keep a homogeneous slice uniform and comparable.
    // These are color limits only. Expand for outliers, including signed energies.
    case Mode::Gravity:
        return {0., std::max(12., maximum)};
    case Mode::Pressure:
        return {0., std::max(400.e9, maximum)};
    case Mode::Density:
        return {0., std::max(12000., maximum)};
    case Mode::SpecificInternalEnergy:
        return {std::min(0., minimum), std::max(5000000., maximum)};
    case Mode::Material:
    case Mode::Plates:
    case Mode::Faults:
    case Mode::NaturalSurface:
    case Mode::CellArea:
    case Mode::CellVolume:
        return {minimum, maximum};
    }
    return {minimum, maximum};
}

[[nodiscard]] inline double constantSurfaceMapFraction(engine::camera::OrbitalDiagnosticOverlayMode mode,
                                                       double value) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if ((mode == Mode::ShearStrength || mode == Mode::ShellThickness) && value == 0.) {
        return 0.;
    }
    return mode == Mode::SolarEnergy || mode == Mode::Lava ? 0.0 : 0.5;
}

// Diagnostic display colors shared by the grid and legend.
[[nodiscard]] inline std::span<const glm::vec3> surfaceMapPalette(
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
    static constexpr std::array reliefColors{
        glm::vec3{53, 34, 86},   glm::vec3{134, 111, 179}, glm::vec3{211, 205, 196},
        glm::vec3{251, 187, 94}, glm::vec3{216, 93, 15},
    };
    // Positive arrivals only. Intrusions and inactive cells have separate swatches.
    static constexpr std::array magmaColors{glm::vec3{236, 82, 26}, glm::vec3{255, 151, 34}, glm::vec3{255, 226, 91}};
    // Separate even the smallest positive deposit from the dark unoccupied cells.
    static constexpr std::array lavaColors{
        glm::vec3{98, 86, 157},   glm::vec3{171, 102, 167}, glm::vec3{228, 129, 128},
        glm::vec3{251, 180, 103}, glm::vec3{255, 242, 174},
    };
    static constexpr std::array deviationColors{
        glm::vec3{20, 33, 99},   glm::vec3{23, 75, 156},   glm::vec3{23, 124, 191},
        glm::vec3{76, 182, 232}, glm::vec3{245, 245, 245}, glm::vec3{255, 163, 83},
        glm::vec3{226, 93, 34},  glm::vec3{174, 45, 28},   glm::vec3{105, 14, 32},
    };
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    switch (mode) {
    case Mode::Magma:
        return magmaColors;
    case Mode::Lava:
        return lavaColors;
    case Mode::Relief:
        return reliefColors;
    case Mode::SurfaceHeight:
    case Mode::MantleFlow:
    case Mode::MixingHeat:
    case Mode::EnergyDeviation:
        return deviationColors;
    case Mode::Temperature:
    case Mode::Pressure:
    case Mode::SolarIrradiance:
        return solarColors;
    case Mode::MeltFraction:
    case Mode::SpecificInternalEnergy:
    case Mode::SolarEnergy:
        return energyColors;
    case Mode::ShellThickness:
    case Mode::Gravity:
    case Mode::CellVolume:
        return volumeColors;
    case Mode::ShearStrength:
    case Mode::Density:
    case Mode::Material:
    case Mode::Plates:
    case Mode::Faults:
    case Mode::NaturalSurface:
    case Mode::CellArea:
        return areaColors;
    }
    return areaColors;
}

[[nodiscard]] inline glm::vec3 surfaceMapColor(double fraction,
                                               engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    const auto colors = surfaceMapPalette(mode);
    const double bounded = std::isfinite(fraction) ? std::clamp(fraction, 0.0, 1.0) : 0.5;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (mode == Mode::Lava && bounded == 0.) {
        return glm::vec3{19, 25, 39} / 255.f;
    }
    const double weightOnRamp = mode == Mode::Lava    ? std::cbrt(bounded)
                                : mode == Mode::Magma ? std::sqrt(bounded)
                                                      : bounded;
    const double position = weightOnRamp * (colors.size() - 1U);
    const auto first = std::min(static_cast<std::size_t>(position), colors.size() - 2U);
    const float weight = static_cast<float>(position - static_cast<double>(first));
    return (colors[first] + weight * (colors[first + 1U] - colors[first])) / 255.0f;
}

} // namespace derivean::render::world
