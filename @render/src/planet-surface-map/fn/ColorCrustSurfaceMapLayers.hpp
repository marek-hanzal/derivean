#pragma once

#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>

namespace derivean::render::world {

inline constexpr glm::vec3 moltenCrustPlaceholderColor{0.18f, 0.16f, 0.20f};
inline constexpr double minimumVisibleCrustThicknessKilometers = 1.0e-3;

inline void colorCrustSurfaceMapLayers(PlanetSurfaceMap& surfaceMap) {
    colorSequentialPlanetSurfaceMapLayer(surfaceMap.crustThickness);

    const std::size_t cellCount = surfaceMap.crustThickness.values.size();
    const glm::vec4 placeholderColor{moltenCrustPlaceholderColor, 1.0f};
    surfaceMap.crustType.colors.assign(cellCount, placeholderColor);
    surfaceMap.crustAge.colors.assign(cellCount, placeholderColor);
    surfaceMap.crustTemperature.colors.assign(cellCount, placeholderColor);
    surfaceMap.crustRadiogenicHeat.colors.assign(cellCount, placeholderColor);
    if (cellCount == 0U) {
        surfaceMap.crustType.minimum = 0.0;
        surfaceMap.crustType.maximum = 0.0;
        surfaceMap.crustAge.minimum = 0.0;
        surfaceMap.crustAge.maximum = 0.0;
        surfaceMap.crustTemperature.minimum = 0.0;
        surfaceMap.crustTemperature.maximum = 0.0;
        surfaceMap.crustRadiogenicHeat.minimum = 0.0;
        surfaceMap.crustRadiogenicHeat.maximum = 0.0;
        return;
    }

    surfaceMap.crustType.minimum = 0.0;
    surfaceMap.crustType.maximum = 100.0;

    double minimumSolidAge = std::numeric_limits<double>::infinity();
    double maximumSolidAge = -std::numeric_limits<double>::infinity();
    double minimumSolidTemperature = std::numeric_limits<double>::infinity();
    double maximumSolidTemperature = -std::numeric_limits<double>::infinity();
    double minimumSolidRadiogenic = std::numeric_limits<double>::infinity();
    double maximumSolidRadiogenic = -std::numeric_limits<double>::infinity();
    bool hasSolidCrust = false;
    bool hasValidCrustTemperature = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (surfaceMap.crustThickness.values[cellIndex] < minimumVisibleCrustThicknessKilometers) {
            continue;
        }
        hasSolidCrust = true;
        const double ageYears = surfaceMap.crustAge.values[cellIndex];
        minimumSolidAge = std::min(minimumSolidAge, ageYears);
        maximumSolidAge = std::max(maximumSolidAge, ageYears);
        const double temperature = surfaceMap.crustTemperature.values[cellIndex];
        if (temperature > 0.0) {
            hasValidCrustTemperature = true;
            minimumSolidTemperature = std::min(minimumSolidTemperature, temperature);
            maximumSolidTemperature = std::max(maximumSolidTemperature, temperature);
        }
        const double radiogenicFlux = surfaceMap.crustRadiogenicHeat.values[cellIndex];
        minimumSolidRadiogenic = std::min(minimumSolidRadiogenic, radiogenicFlux);
        maximumSolidRadiogenic = std::max(maximumSolidRadiogenic, radiogenicFlux);
    }

    surfaceMap.crustAge.minimum = hasSolidCrust ? minimumSolidAge : 0.0;
    surfaceMap.crustAge.maximum = hasSolidCrust ? maximumSolidAge : 0.0;
    surfaceMap.crustTemperature.minimum = hasValidCrustTemperature ? minimumSolidTemperature : 0.0;
    surfaceMap.crustTemperature.maximum = hasValidCrustTemperature ? maximumSolidTemperature : 0.0;
    surfaceMap.crustRadiogenicHeat.minimum = hasSolidCrust ? minimumSolidRadiogenic : 0.0;
    surfaceMap.crustRadiogenicHeat.maximum = hasSolidCrust ? maximumSolidRadiogenic : 0.0;

    const double temperatureSpan = surfaceMap.crustTemperature.maximum - surfaceMap.crustTemperature.minimum;
    const double maximumRadiogenic = surfaceMap.crustRadiogenicHeat.maximum;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (surfaceMap.crustThickness.values[cellIndex] < minimumVisibleCrustThicknessKilometers) {
            continue;
        }
        const double continentalFraction = surfaceMap.crustType.values[cellIndex] * 0.01;
        surfaceMap.crustType.colors[cellIndex] = glm::vec4{crustCompositionColor(continentalFraction), 1.0f};

        const double normalizedAge =
            normalizeLogarithmicCrustAgeFraction(surfaceMap.crustAge.values[cellIndex], surfaceMap.crustAge.maximum);
        surfaceMap.crustAge.colors[cellIndex] = glm::vec4{crustAgeRampColor(normalizedAge), 1.0f};

        if (surfaceMap.crustTemperature.values[cellIndex] > 0.0) {
            const double temperatureFraction =
                temperatureSpan > 1.0e-12
                    ? std::clamp((surfaceMap.crustTemperature.values[cellIndex] - surfaceMap.crustTemperature.minimum) /
                                     temperatureSpan,
                                 0.0, 1.0)
                    : 0.5;
            surfaceMap.crustTemperature.colors[cellIndex] = glm::vec4{surfaceMapColor(temperatureFraction), 1.0f};
        }

        const double radiogenicFraction =
            maximumRadiogenic > 1.0e-12
                ? std::clamp(surfaceMap.crustRadiogenicHeat.values[cellIndex] / maximumRadiogenic, 0.0, 1.0)
                : 0.0;
        surfaceMap.crustRadiogenicHeat.colors[cellIndex] = glm::vec4{surfaceMapColor(radiogenicFraction), 1.0f};
    }
}

} // namespace derivean::render::world
