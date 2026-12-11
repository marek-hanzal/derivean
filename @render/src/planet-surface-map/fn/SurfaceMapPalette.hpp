#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world {

[[nodiscard]] inline glm::vec3 interpolatePaletteStops(std::span<const glm::vec3> stops, double fraction,
                                                       double nonFiniteFallback = 0.5) noexcept {
    const double clampedFraction = std::isfinite(fraction) ? std::clamp(fraction, 0.0, 1.0) : nonFiniteFallback;
    const double position = clampedFraction * static_cast<double>(stops.size() - 1U);
    const auto first = std::min(static_cast<std::size_t>(position), stops.size() - 2U);
    const float weight = static_cast<float>(position - static_cast<double>(first));
    return stops[first] + weight * (stops[first + 1U] - stops[first]);
}

[[nodiscard]] inline glm::vec3 surfaceMapColor(double fraction) noexcept {
    // Display-space sequential palette shared by the map and its legend.
    constexpr std::array colors{
        glm::vec3{55.0f, 68.0f, 158.0f},  glm::vec3{38.0f, 135.0f, 192.0f}, glm::vec3{90.0f, 195.0f, 174.0f},
        glm::vec3{245.0f, 190.0f, 75.0f}, glm::vec3{222.0f, 86.0f, 58.0f},
    };
    return interpolatePaletteStops(colors, fraction) / 255.0f;
}

// Perceptually uniform diverging palette (Crameri 2026 `vik`, 9 exact sRGB stops resampled at eighth
// intervals from `vik.txt`, commit `1c09125b`) shared by signed mantle convection maps and legend.
// fraction = 0.0 -> strong cold downwelling, 0.5 -> neutral, 1.0 -> strong hot upwelling.
[[nodiscard]] inline glm::vec3 divergingConvectionColor(double fraction) noexcept {
    constexpr std::array colors{
        glm::vec3{0.0088f, 0.0376f, 0.1528f}, glm::vec3{0.1724f, 0.2867f, 0.4068f},
        glm::vec3{0.3163f, 0.5041f, 0.6252f}, glm::vec3{0.6183f, 0.7325f, 0.8024f},
        glm::vec3{0.9664f, 0.9608f, 0.9587f}, glm::vec3{0.8246f, 0.6922f, 0.6257f},
        glm::vec3{0.6614f, 0.4415f, 0.3374f}, glm::vec3{0.4216f, 0.2382f, 0.1916f},
        glm::vec3{0.1529f, 0.0138f, 0.0319f},
    };
    return interpolatePaletteStops(colors, fraction);
}

// Categorical muted-geological sRGB palette for distinct tectonic plate identifiers (0 = molten magma ocean).
// Chosen for clear visual separation beneath white velocity arrows and red/blue/gold plate boundary lines.
[[nodiscard]] inline glm::vec3 tectonicPlateColor(std::uint32_t plateIdentifier) noexcept {
    if (plateIdentifier == 0U) {
        return glm::vec3{0.18f, 0.16f, 0.20f};
    }
    constexpr std::array palette{
        glm::vec3{0.31f, 0.49f, 0.62f}, glm::vec3{0.69f, 0.49f, 0.34f}, glm::vec3{0.38f, 0.58f, 0.45f},
        glm::vec3{0.58f, 0.41f, 0.60f}, glm::vec3{0.71f, 0.62f, 0.36f}, glm::vec3{0.32f, 0.56f, 0.56f},
        glm::vec3{0.64f, 0.38f, 0.42f}, glm::vec3{0.46f, 0.55f, 0.36f}, glm::vec3{0.41f, 0.43f, 0.64f},
        glm::vec3{0.66f, 0.53f, 0.44f}, glm::vec3{0.36f, 0.51f, 0.49f}, glm::vec3{0.57f, 0.47f, 0.52f},
    };
    return palette[(plateIdentifier - 1U) % palette.size()];
}

// Geological composition palette for crust type (0 = oceanic basalt, 0.5 = volcanic arc, 1 = felsic continent).
[[nodiscard]] inline glm::vec3 crustCompositionColor(double continentalFraction) noexcept {
    constexpr std::array colors{
        glm::vec3{0.14f, 0.27f, 0.44f}, glm::vec3{0.25f, 0.48f, 0.54f}, glm::vec3{0.74f, 0.69f, 0.51f},
        glm::vec3{0.79f, 0.55f, 0.36f}, glm::vec3{0.66f, 0.32f, 0.24f},
    };
    return interpolatePaletteStops(colors, continentalFraction, 0.0);
}

// EarthByte-style perceptual crust-age color ramp (Muller et al. 2008): 0 = young red ridges, 1 = ancient violet
// cratons.
[[nodiscard]] inline glm::vec3 crustAgeRampColor(double normalizedFraction) noexcept {
    constexpr std::array colors{
        glm::vec3{0.84f, 0.17f, 0.16f}, glm::vec3{0.93f, 0.47f, 0.18f}, glm::vec3{0.94f, 0.80f, 0.26f},
        glm::vec3{0.34f, 0.72f, 0.42f}, glm::vec3{0.17f, 0.58f, 0.76f}, glm::vec3{0.25f, 0.33f, 0.68f},
        glm::vec3{0.37f, 0.20f, 0.52f},
    };
    return interpolatePaletteStops(colors, normalizedFraction, 0.0);
}

[[nodiscard]] inline double normalizeLogarithmicCrustAgeFraction(double ageMillionYears,
                                                                 double maximumAgeMillionYears) noexcept {
    constexpr double crustAgeLogarithmicScaleMillionYears = 50.0;
    if (!std::isfinite(ageMillionYears) || !std::isfinite(maximumAgeMillionYears) || maximumAgeMillionYears <= 1.0e-9) {
        return 0.0;
    }
    const double denominator = std::log1p(maximumAgeMillionYears / crustAgeLogarithmicScaleMillionYears);
    if (denominator <= 1.0e-12) {
        return 0.0;
    }
    return std::clamp(std::log1p(std::max(0.0, ageMillionYears) / crustAgeLogarithmicScaleMillionYears) / denominator,
                      0.0, 1.0);
}

// Zero-datum anchored hypsometric normalization: negative elevations map into [0.0, 0.5) (bathymetry) and
// non-negative elevations map into [0.5, 1.0] (topography), keeping 0 m fixed at the shoreline break.
[[nodiscard]] inline double normalizeHypsometricElevationFraction(double elevationMeters, double minimumElevationMeters,
                                                                  double maximumElevationMeters) noexcept {
    if (!std::isfinite(elevationMeters)) {
        return 0.5;
    }
    const double negativeExtent = std::isfinite(minimumElevationMeters) ? std::max(0.0, -minimumElevationMeters) : 0.0;
    const double positiveExtent = std::isfinite(maximumElevationMeters) ? std::max(0.0, maximumElevationMeters) : 0.0;
    if (elevationMeters < 0.0) {
        if (negativeExtent <= 1.0e-6) {
            return 0.5;
        }
        const double bathymetryFraction = 0.5 * (1.0 + std::clamp(elevationMeters / negativeExtent, -1.0, 0.0));
        return std::min(bathymetryFraction, 0.499999);
    }
    if (positiveExtent <= 1.0e-6) {
        return 0.5;
    }
    return 0.5 + 0.5 * std::clamp(elevationMeters / positiveExtent, 0.0, 1.0);
}

// ETOPO1-inspired hypsometric bathymetry/topography ramp (Amante & Eakins 2009):
// [0.0, 0.5) = deep trench indigo -> abyssal blue -> ridge teal -> shelf cyan;
// [0.5, 1.0] = coastal sage -> continental ochre -> highland rust-brown -> alpine off-white.
[[nodiscard]] inline glm::vec3 hypsometricElevationColor(double normalizedFraction) noexcept {
    if (!std::isfinite(normalizedFraction)) {
        return glm::vec3{0.46f, 0.60f, 0.44f};
    }
    if (normalizedFraction < 0.5) {
        constexpr std::array bathymetryColors{
            glm::vec3{0.05f, 0.10f, 0.28f},
            glm::vec3{0.09f, 0.24f, 0.48f},
            glm::vec3{0.16f, 0.44f, 0.62f},
            glm::vec3{0.35f, 0.64f, 0.72f},
        };
        return interpolatePaletteStops(bathymetryColors, normalizedFraction * 2.0, 1.0);
    }
    constexpr std::array topographyColors{
        glm::vec3{0.46f, 0.60f, 0.44f},
        glm::vec3{0.74f, 0.68f, 0.46f},
        glm::vec3{0.66f, 0.42f, 0.28f},
        glm::vec3{0.92f, 0.90f, 0.88f},
    };
    return interpolatePaletteStops(topographyColors, (normalizedFraction - 0.5) * 2.0, 0.0);
}

} // namespace derivean::render::world
