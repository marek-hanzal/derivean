// Cohesive diagnostic planetary map-layer colorizer (~315 lines): builds sea-level-anchored hypsometric elevation,
// generic scalar diagnostic layers, cyclic OKLab crustal-motion velocity, and log10 crustal-strain/damage maps.
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"

#include <algorithm>
#include <array>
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
constexpr double minimumNegativeHypsometricScaleMeters = -1500.0;
constexpr double minimumPositiveHypsometricScaleMeters = 2500.0;

struct HypsometricColorStop {
    double normalizedPosition = 0.0;
    glm::vec3 colorRgb{};
};

// Sea-level-anchored hypsometric elevation ramp: 0.0 m sits strictly at normalized = 0.5 (ocean-to-land transition),
// mapping [min(p01, -1500 m), 0 m) across deep ocean navy -> shallow shelf turquoise and [0 m, max(p995, +2500 m)]
// across lowland olive/green -> highland ochre/tan -> high mountain stone -> alpine snow/ivory.
constexpr std::array<HypsometricColorStop, 8U> seaLevelAnchoredHypsometricStops{{
    {0.00, {0.05f, 0.11f, 0.24f}},
    {0.25, {0.11f, 0.23f, 0.39f}},
    {0.48, {0.18f, 0.42f, 0.48f}},
    {0.50, {0.28f, 0.44f, 0.36f}},
    {0.58, {0.37f, 0.48f, 0.33f}},
    {0.72, {0.68f, 0.54f, 0.33f}},
    {0.88, {0.84f, 0.75f, 0.62f}},
    {1.00, {0.97f, 0.96f, 0.93f}},
}};

[[nodiscard]] glm::vec3 sampleSeaLevelHypsometricColor(double normalizedPosition) noexcept {
    const double clamped = std::clamp(normalizedPosition, 0.0, 1.0);
    for (std::size_t stopIndex = 0U; stopIndex + 1U < seaLevelAnchoredHypsometricStops.size(); ++stopIndex) {
        const auto& lowerStop = seaLevelAnchoredHypsometricStops[stopIndex];
        const auto& upperStop = seaLevelAnchoredHypsometricStops[stopIndex + 1U];
        if (clamped <= upperStop.normalizedPosition || stopIndex + 2U == seaLevelAnchoredHypsometricStops.size()) {
            const double span = upperStop.normalizedPosition - lowerStop.normalizedPosition;
            const float localFraction =
                span > 1.0e-12
                    ? static_cast<float>(std::clamp((clamped - lowerStop.normalizedPosition) / span, 0.0, 1.0))
                    : 0.0f;
            return glm::mix(lowerStop.colorRgb, upperStop.colorRgb, localFraction);
        }
    }
    return seaLevelAnchoredHypsometricStops.back().colorRgb;
}

[[nodiscard]] double computeQuantileValue(std::vector<double>& scratchValues, double quantileFraction) noexcept {
    if (scratchValues.empty()) {
        return 0.0;
    }
    const double clampedFraction = std::clamp(quantileFraction, 0.0, 1.0);
    const auto targetIndex =
        static_cast<std::size_t>(std::floor(clampedFraction * static_cast<double>(scratchValues.size() - 1U)));
    std::nth_element(scratchValues.begin(), scratchValues.begin() + static_cast<std::ptrdiff_t>(targetIndex),
                     scratchValues.end());
    return scratchValues[targetIndex];
}

[[nodiscard]] double normalizeSeaLevelAnchoredElevation(double elevationMeters, double negativeBoundMeters,
                                                        double positiveBoundMeters) noexcept {
    if (elevationMeters < 0.0) {
        const double oceanDepthFraction = std::clamp(elevationMeters / negativeBoundMeters, 0.0, 1.0);
        return 0.5 * (1.0 - oceanDepthFraction);
    }
    const double landHeightFraction = std::clamp(elevationMeters / positiveBoundMeters, 0.0, 1.0);
    return 0.5 + 0.5 * landHeightFraction;
}

[[nodiscard]] DiagnosticSurfaceLayerData buildSeaLevelAnchoredHypsometricLayer(std::string label, std::string unit,
                                                                               std::span<const double> values) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    for (std::size_t swatchIndex = 0U; swatchIndex < diagnosticLegendSwatchCount; ++swatchIndex) {
        const double fraction =
            static_cast<double>(swatchIndex) / static_cast<double>(diagnosticLegendSwatchCount - 1U);
        layer.legendSwatchColors[swatchIndex] = sampleSeaLevelHypsometricColor(fraction);
    }
    if (values.empty()) {
        return layer;
    }

    std::vector<double> finiteValues;
    finiteValues.reserve(values.size());
    double rawMinimum = 0.0;
    double rawMaximum = 0.0;
    bool hasFiniteValue = false;
    for (double value : values) {
        if (!std::isfinite(value)) {
            continue;
        }
        finiteValues.push_back(value);
        if (!hasFiniteValue) {
            rawMinimum = value;
            rawMaximum = value;
            hasFiniteValue = true;
        } else {
            rawMinimum = std::min(rawMinimum, value);
            rawMaximum = std::max(rawMaximum, value);
        }
    }

    layer.minimumValue = rawMinimum;
    layer.maximumValue = rawMaximum;
    const double percentileOne = computeQuantileValue(finiteValues, 0.01);
    const double percentileNinetyNinePointFive = computeQuantileValue(finiteValues, 0.995);
    const double negativeBoundMeters = std::min(percentileOne, minimumNegativeHypsometricScaleMeters);
    const double positiveBoundMeters = std::max(percentileNinetyNinePointFive, minimumPositiveHypsometricScaleMeters);

    layer.colorsAndScalars.resize(values.size());
    for (std::size_t cellIndex = 0U; cellIndex < values.size(); ++cellIndex) {
        const double rawValue = std::isfinite(values[cellIndex]) ? values[cellIndex] : 0.0;
        const double normalized =
            normalizeSeaLevelAnchoredElevation(rawValue, negativeBoundMeters, positiveBoundMeters);
        const glm::vec3 color = sampleSeaLevelHypsometricColor(normalized);
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(rawValue)};
    }

    const double rawSpan = layer.maximumValue - layer.minimumValue;
    if (rawSpan > 1.0e-12) {
        for (std::size_t swatchIndex = 0U; swatchIndex < diagnosticLegendSwatchCount; ++swatchIndex) {
            const double fraction =
                static_cast<double>(swatchIndex) / static_cast<double>(diagnosticLegendSwatchCount - 1U);
            const double legendElevation = layer.minimumValue + fraction * rawSpan;
            const double normalized =
                normalizeSeaLevelAnchoredElevation(legendElevation, negativeBoundMeters, positiveBoundMeters);
            layer.legendSwatchColors[swatchIndex] = sampleSeaLevelHypsometricColor(normalized);
        }
    }
    return layer;
}

} // namespace

DiagnosticSurfaceLayerData buildScalarDiagnosticLayer(std::string label, std::string unit,
                                                      std::span<const double> values, ScalarDiagnosticPalette palette) {
    if (palette == ScalarDiagnosticPalette::HypsometricElevation) {
        return buildSeaLevelAnchoredHypsometricLayer(std::move(label), std::move(unit), values);
    }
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
