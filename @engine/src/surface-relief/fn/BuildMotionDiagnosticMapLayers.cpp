#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "fast-mathematics/fn/FastArcTangent.hpp"
#include "fast-mathematics/fn/FastPower.hpp"
#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double metersPerSecondToCentimetersPerYear = 3.15576e9;

[[nodiscard]] DiagnosticSurfaceLayerData buildHorizontalMotionDiagnosticLayer(
    std::string label, std::span<const double> eastVelocitiesMetersPerSecond,
    std::span<const double> northVelocitiesMetersPerSecond, std::uint32_t cellCount) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
    layer.unit = "cm/yr";
    constexpr glm::vec3 staticSlateColor{0.10f, 0.12f, 0.16f};
    for (std::size_t swatchIndex = 0U; swatchIndex < diagnosticLegendSwatchCount; ++swatchIndex) {
        const double fraction =
            static_cast<double>(swatchIndex) / static_cast<double>(diagnosticLegendSwatchCount - 1U);
        const double azimuth = -std::numbers::pi + 2.0 * std::numbers::pi * fraction;
        const float visibility = static_cast<float>(fastMathematics::evaluateFastPower(fraction, 0.55));
        layer.legendSwatchColors[swatchIndex] =
            glm::mix(staticSlateColor, detail::evaluateCyclicAzimuthSrgb(azimuth), visibility);
    }
    if (cellCount == 0U) {
        return layer;
    }
    layer.colorsAndScalars.assign(cellCount, glm::vec4{staticSlateColor, 0.0f});
    if (eastVelocitiesMetersPerSecond.size() != cellCount || northVelocitiesMetersPerSecond.size() != cellCount) {
        return layer;
    }

    std::vector<double> speedsCentimetersPerYear(cellCount, 0.0);
    double maximumSpeed = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double east =
            std::isfinite(eastVelocitiesMetersPerSecond[cellIndex]) ? eastVelocitiesMetersPerSecond[cellIndex] : 0.0;
        const double north =
            std::isfinite(northVelocitiesMetersPerSecond[cellIndex]) ? northVelocitiesMetersPerSecond[cellIndex] : 0.0;
        const double speed = std::hypot(east, north) * metersPerSecondToCentimetersPerYear;
        speedsCentimetersPerYear[cellIndex] = speed;
        maximumSpeed = std::max(maximumSpeed, speed);
    }

    layer.maximumValue = maximumSpeed;
    const double inverseReferenceMaximum = 1.0 / std::max(maximumSpeed, 0.25);
    std::vector<double> cellAzimuthsRadians(cellCount, 0.0);
    std::vector<double> normalizedSpeeds(cellCount, 0.0);
    std::vector<double> visibilityWeights(cellCount, 0.0);
    fastMathematics::evaluateFastTwoArgumentArcTangentBatch(northVelocitiesMetersPerSecond.data(),
                                                            eastVelocitiesMetersPerSecond.data(),
                                                            cellAzimuthsRadians.data(), cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        normalizedSpeeds[cellIndex] =
            std::clamp(speedsCentimetersPerYear[cellIndex] * inverseReferenceMaximum, 0.0, 1.0);
    }
    fastMathematics::evaluateFastPowerScalarExponentBatch(normalizedSpeeds.data(), 0.55, visibilityWeights.data(),
                                                          cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double speed = speedsCentimetersPerYear[cellIndex];
        if (!(speed > 1.0e-6)) {
            continue;
        }
        const float visibility = static_cast<float>(visibilityWeights[cellIndex]);
        layer.colorsAndScalars[cellIndex] = glm::vec4{
            glm::mix(staticSlateColor, detail::evaluateCyclicAzimuthSrgb(cellAzimuthsRadians[cellIndex]), visibility),
            static_cast<float>(speed)};
    }
    return layer;
}

} // namespace

DiagnosticSurfaceLayerData buildCrustalMotionDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                             std::uint32_t cellCount) {
    return buildHorizontalMotionDiagnosticLayer(
        "Crustal motion",
        columns != nullptr ? std::span<const double>(columns->plateVelocityEastMetersPerSecond)
                           : std::span<const double>{},
        columns != nullptr ? std::span<const double>(columns->plateVelocityNorthMetersPerSecond)
                           : std::span<const double>{},
        cellCount);
}

DiagnosticSurfaceLayerData buildMantleFlowDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                          std::uint32_t cellCount) {
    return buildHorizontalMotionDiagnosticLayer(
        "Mantle convection",
        columns != nullptr ? std::span<const double>(columns->mantleVelocityEastMetersPerSecond)
                           : std::span<const double>{},
        columns != nullptr ? std::span<const double>(columns->mantleVelocityNorthMetersPerSecond)
                           : std::span<const double>{},
        cellCount);
}

} // namespace derivean::engine::surfaceExplorer
