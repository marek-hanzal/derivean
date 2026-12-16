#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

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
constexpr double minimumLogStrainRatePerSecond = -18.0;
constexpr double referenceUpperLogStrainRatePerSecond = -13.0;
constexpr double minimumStrainRatePerSecond = 1.0e-18;

} // namespace

DiagnosticSurfaceLayerData buildScalarDiagnosticLayer(std::string label, std::string unit,
                                                      std::span<const double> values, ScalarDiagnosticPalette palette) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    const auto stops = detail::selectPaletteStops(palette);
    detail::fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (values.empty()) {
        return layer;
    }

    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(values);
    layer.minimumValue = std::isfinite(*minimumIterator) ? *minimumIterator : 0.0;
    layer.maximumValue = std::isfinite(*maximumIterator) ? *maximumIterator : layer.minimumValue;
    const double span = layer.maximumValue - layer.minimumValue;
    const double inverseSpan = span > 1.0e-12 ? (1.0 / span) : 0.0;
    layer.colorsAndScalars.resize(values.size());
    for (std::size_t cellIndex = 0U; cellIndex < values.size(); ++cellIndex) {
        const double rawValue = std::isfinite(values[cellIndex]) ? values[cellIndex] : layer.minimumValue;
        const double normalized = inverseSpan > 0.0 ? ((rawValue - layer.minimumValue) * inverseSpan) : 0.5;
        const glm::vec3 color = detail::sampleColorStops(stops, normalized);
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(rawValue)};
    }
    return layer;
}

DiagnosticSurfaceLayerData buildElevationDiagnosticLayer(std::span<const double> elevationsMeters) {
    return buildScalarDiagnosticLayer("Elevation", "m", elevationsMeters,
                                      ScalarDiagnosticPalette::HypsometricElevation);
}

DiagnosticSurfaceLayerData buildCrustalMotionDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = "Crustal motion";
    layer.unit = "cm/yr";
    layer.minimumValue = 0.0;
    layer.maximumValue = 0.0;

    constexpr glm::vec3 staticSlateColor{0.10f, 0.12f, 0.16f};
    for (std::size_t swatchIndex = 0U; swatchIndex < diagnosticLegendSwatchCount; ++swatchIndex) {
        const double fraction =
            static_cast<double>(swatchIndex) / static_cast<double>(diagnosticLegendSwatchCount - 1U);
        const double azimuth = -std::numbers::pi + 2.0 * std::numbers::pi * fraction;
        const float visibility = static_cast<float>(std::pow(fraction, 0.55));
        layer.legendSwatchColors[swatchIndex] =
            glm::mix(staticSlateColor, detail::evaluateCyclicAzimuthSrgb(azimuth), visibility);
    }

    if (cellCount == 0U) {
        return layer;
    }
    layer.colorsAndScalars.assign(cellCount, glm::vec4{staticSlateColor, 0.0f});

    const bool hasVelocityField = crustalSurface != nullptr &&
                                  crustalSurface->plateVelocityEastMetersPerSecond.size() == cellCount &&
                                  crustalSurface->plateVelocityNorthMetersPerSecond.size() == cellCount;
    if (!hasVelocityField) {
        return layer;
    }

    std::vector<double> speedsCentimetersPerYear(cellCount, 0.0);
    double maximumSpeed = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float rawEast = crustalSurface->plateVelocityEastMetersPerSecond[cellIndex];
        const float rawNorth = crustalSurface->plateVelocityNorthMetersPerSecond[cellIndex];
        const double velocityEast = std::isfinite(rawEast) ? static_cast<double>(rawEast) : 0.0;
        const double velocityNorth = std::isfinite(rawNorth) ? static_cast<double>(rawNorth) : 0.0;
        const double speed = std::hypot(velocityEast, velocityNorth) * metersPerSecondToCentimetersPerYear;
        speedsCentimetersPerYear[cellIndex] = speed;
        maximumSpeed = std::max(maximumSpeed, speed);
    }

    layer.maximumValue = maximumSpeed;
    const double inverseReferenceMaximum = 1.0 / std::max(maximumSpeed, 0.25);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double speed = speedsCentimetersPerYear[cellIndex];
        if (!(speed > 1.0e-6)) {
            layer.colorsAndScalars[cellIndex] = glm::vec4{staticSlateColor, 0.0f};
            continue;
        }
        const double velocityEast = static_cast<double>(crustalSurface->plateVelocityEastMetersPerSecond[cellIndex]);
        const double velocityNorth = static_cast<double>(crustalSurface->plateVelocityNorthMetersPerSecond[cellIndex]);
        const double azimuth = std::atan2(velocityNorth, velocityEast);
        const float chromaVisibility =
            static_cast<float>(std::pow(std::clamp(speed * inverseReferenceMaximum, 0.0, 1.0), 0.55));
        const glm::vec3 color =
            glm::mix(staticSlateColor, detail::evaluateCyclicAzimuthSrgb(azimuth), chromaVisibility);
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(speed)};
    }
    return layer;
}

DiagnosticSurfaceLayerData buildCrustalStrainDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = "Crustal strain & damage";
    layer.unit = "log10(1/s)";
    layer.minimumValue = minimumLogStrainRatePerSecond;
    layer.maximumValue = minimumLogStrainRatePerSecond;
    detail::fillLegendSwatchesFromStops(detail::strainAndDamageStops, layer.legendSwatchColors);

    if (cellCount == 0U) {
        return layer;
    }
    layer.colorsAndScalars.assign(
        cellCount, glm::vec4{detail::strainAndDamageStops.front(), static_cast<float>(minimumLogStrainRatePerSecond)});

    const bool hasStrainField =
        crustalSurface != nullptr && crustalSurface->strainRateInvariantPerSecond.size() == cellCount;
    const bool hasDamageField = crustalSurface != nullptr && crustalSurface->plasticDamage.size() == cellCount;
    if (!hasStrainField && !hasDamageField) {
        return layer;
    }

    double maximumObservedLogStrain = minimumLogStrainRatePerSecond;
    double minimumObservedLogStrain = referenceUpperLogStrainRatePerSecond;
    bool anyActiveStrain = false;
    if (hasStrainField) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const float rawRate = crustalSurface->strainRateInvariantPerSecond[cellIndex];
            if (std::isfinite(rawRate) && rawRate > static_cast<float>(minimumStrainRatePerSecond)) {
                const double logRate = std::log10(static_cast<double>(rawRate));
                maximumObservedLogStrain = std::max(maximumObservedLogStrain, logRate);
                minimumObservedLogStrain = std::min(minimumObservedLogStrain, logRate);
                anyActiveStrain = true;
            }
        }
    }

    const double upperLogRange = std::max(maximumObservedLogStrain, referenceUpperLogStrainRatePerSecond);
    const double inverseLogSpan = 1.0 / std::max(upperLogRange - minimumLogStrainRatePerSecond, 1.0);
    layer.minimumValue = anyActiveStrain ? std::max(minimumObservedLogStrain, minimumLogStrainRatePerSecond)
                                         : minimumLogStrainRatePerSecond;
    layer.maximumValue = anyActiveStrain ? maximumObservedLogStrain : minimumLogStrainRatePerSecond;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        double logStrain = minimumLogStrainRatePerSecond;
        double strainSignal = 0.0;
        if (hasStrainField) {
            const float rawRate = crustalSurface->strainRateInvariantPerSecond[cellIndex];
            if (std::isfinite(rawRate) && rawRate > static_cast<float>(minimumStrainRatePerSecond)) {
                logStrain = std::log10(static_cast<double>(rawRate));
                strainSignal = std::clamp((logStrain - minimumLogStrainRatePerSecond) * inverseLogSpan, 0.0, 1.0);
            }
        }
        double damageSignal = 0.0;
        if (hasDamageField) {
            const float rawDamage = crustalSurface->plasticDamage[cellIndex];
            if (std::isfinite(rawDamage)) {
                damageSignal = std::clamp(static_cast<double>(rawDamage), 0.0, 1.0);
            }
        }
        const double peakActivity = std::max(strainSignal, damageSignal);
        const double blendedActivity = 0.55 * strainSignal + 0.45 * damageSignal;
        const double compositeActivity = std::clamp(0.55 * peakActivity + 0.45 * blendedActivity, 0.0, 1.0);
        const glm::vec3 color = detail::sampleColorStops(detail::strainAndDamageStops, compositeActivity);
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(logStrain)};
    }
    return layer;
}

} // namespace derivean::engine::surfaceExplorer
