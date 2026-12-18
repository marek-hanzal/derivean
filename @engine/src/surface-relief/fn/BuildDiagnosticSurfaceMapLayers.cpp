// Cohesive diagnostic planetary map-layer colorizer (~535 lines): builds sea-level-anchored hypsometric elevation,
// generic & Stage 0-6 crustal scalar diagnostic layers, adaptive-log heat flux, OKLab motion/mantle flow, and strain.
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"
#include "surface-relief/fn/InterpolateMantleHorizontalVelocity.hpp"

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

[[nodiscard]] DiagnosticSurfaceLayerData buildHorizontalMotionDiagnosticLayer(
    std::string label, std::span<const float> eastVelocitiesMetersPerSecond,
    std::span<const float> northVelocitiesMetersPerSecond, std::uint32_t cellCount) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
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

    if (eastVelocitiesMetersPerSecond.size() != cellCount || northVelocitiesMetersPerSecond.size() != cellCount) {
        return layer;
    }

    std::vector<double> speedsCentimetersPerYear(cellCount, 0.0);
    double maximumSpeed = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float rawEast = eastVelocitiesMetersPerSecond[cellIndex];
        const float rawNorth = northVelocitiesMetersPerSecond[cellIndex];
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
        const double velocityEast = static_cast<double>(eastVelocitiesMetersPerSecond[cellIndex]);
        const double velocityNorth = static_cast<double>(northVelocitiesMetersPerSecond[cellIndex]);
        const double azimuth = std::atan2(velocityNorth, velocityEast);
        const float chromaVisibility =
            static_cast<float>(std::pow(std::clamp(speed * inverseReferenceMaximum, 0.0, 1.0), 0.55));
        const glm::vec3 color =
            glm::mix(staticSlateColor, detail::evaluateCyclicAzimuthSrgb(azimuth), chromaVisibility);
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(speed)};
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
    const std::span<const float> eastVelocities =
        crustalSurface != nullptr ? std::span<const float>(crustalSurface->plateVelocityEastMetersPerSecond)
                                  : std::span<const float>{};
    const std::span<const float> northVelocities =
        crustalSurface != nullptr ? std::span<const float>(crustalSurface->plateVelocityNorthMetersPerSecond)
                                  : std::span<const float>{};
    return buildHorizontalMotionDiagnosticLayer("Crustal motion", eastVelocities, northVelocities, cellCount);
}

DiagnosticSurfaceLayerData buildCrustalStrainDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = "Crustal strain rate";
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
    if (!hasStrainField) {
        return layer;
    }

    double maximumObservedLogStrain = minimumLogStrainRatePerSecond;
    double minimumObservedLogStrain = referenceUpperLogStrainRatePerSecond;
    bool anyActiveStrain = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float rawRate = crustalSurface->strainRateInvariantPerSecond[cellIndex];
        if (std::isfinite(rawRate) && rawRate > static_cast<float>(minimumStrainRatePerSecond)) {
            const double logRate = std::log10(static_cast<double>(rawRate));
            maximumObservedLogStrain = std::max(maximumObservedLogStrain, logRate);
            minimumObservedLogStrain = std::min(minimumObservedLogStrain, logRate);
            anyActiveStrain = true;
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
        const float rawRate = crustalSurface->strainRateInvariantPerSecond[cellIndex];
        if (std::isfinite(rawRate) && rawRate > static_cast<float>(minimumStrainRatePerSecond)) {
            logStrain = std::log10(static_cast<double>(rawRate));
            strainSignal = std::clamp((logStrain - minimumLogStrainRatePerSecond) * inverseLogSpan, 0.0, 1.0);
        }
        const glm::vec3 color = detail::sampleColorStops(detail::strainAndDamageStops, strainSignal);
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(logStrain)};
    }
    return layer;
}

namespace {

[[nodiscard]] DiagnosticSurfaceLayerData buildScaledCrustalFieldLayer(std::string label, std::string unit,
                                                                      std::span<const float> fieldValues,
                                                                      std::uint32_t cellCount, double scaleFactor,
                                                                      bool clampUnitRange,
                                                                      ScalarDiagnosticPalette palette) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    layer.minimumValue = 0.0;
    layer.maximumValue = 0.0;
    const auto stops = detail::selectPaletteStops(palette);
    detail::fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (cellCount == 0U) {
        return layer;
    }
    layer.colorsAndScalars.assign(cellCount, glm::vec4{stops.front(), 0.0f});
    if (fieldValues.size() != cellCount) {
        return layer;
    }

    const auto sanitizeScaledValue = [&](float rawValue) noexcept -> double {
        if (!std::isfinite(rawValue)) {
            return 0.0;
        }
        const double scaled = std::max(0.0, static_cast<double>(rawValue) * scaleFactor);
        return clampUnitRange ? std::clamp(scaled, 0.0, 1.0) : scaled;
    };

    double rawMinimum = 0.0;
    double rawMaximum = 0.0;
    bool hasAnyValue = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double scaled = sanitizeScaledValue(fieldValues[cellIndex]);
        if (!hasAnyValue) {
            rawMinimum = scaled;
            rawMaximum = scaled;
            hasAnyValue = true;
        } else {
            rawMinimum = std::min(rawMinimum, scaled);
            rawMaximum = std::max(rawMaximum, scaled);
        }
    }

    layer.minimumValue = rawMinimum;
    layer.maximumValue = rawMaximum;
    if (!(rawMaximum > 1.0e-12)) {
        return layer;
    }

    const double span = rawMaximum - rawMinimum;
    const double inverseSpan = span > 1.0e-12 ? (1.0 / span) : 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double scaled = sanitizeScaledValue(fieldValues[cellIndex]);
        const double normalized = inverseSpan > 0.0 ? std::clamp((scaled - rawMinimum) * inverseSpan, 0.0, 1.0) : 0.5;
        const glm::vec3 color = detail::sampleColorStops(stops, normalized);
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(scaled)};
    }
    return layer;
}

} // namespace

DiagnosticSurfaceLayerData buildHeatFluxDiagnosticLayer(std::span<const double> surfaceHeatFluxWattsPerSquareMeter) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = "Surface heat flux";
    layer.unit = "W/m^2";
    layer.minimumValue = 0.0;
    layer.maximumValue = 0.0;
    const auto stops = detail::selectPaletteStops(ScalarDiagnosticPalette::Thermal);
    detail::fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (surfaceHeatFluxWattsPerSquareMeter.empty()) {
        return layer;
    }

    layer.colorsAndScalars.assign(surfaceHeatFluxWattsPerSquareMeter.size(), glm::vec4{stops.front(), 0.0f});
    double rawMinimum = 0.0;
    double rawMaximum = 0.0;
    bool hasFiniteValue = false;
    for (const double rawFlux : surfaceHeatFluxWattsPerSquareMeter) {
        const double flux = std::isfinite(rawFlux) ? std::max(0.0, rawFlux) : 0.0;
        if (!hasFiniteValue) {
            rawMinimum = flux;
            rawMaximum = flux;
            hasFiniteValue = true;
        } else {
            rawMinimum = std::min(rawMinimum, flux);
            rawMaximum = std::max(rawMaximum, flux);
        }
    }
    layer.minimumValue = rawMinimum;
    layer.maximumValue = rawMaximum;
    if (!(rawMaximum > 1.0e-12)) {
        return layer;
    }

    const double span = rawMaximum - rawMinimum;
    const bool useLogarithmicTransfer = rawMaximum > std::max(rawMinimum, 1.0) * 10.0;
    const double minimumLogarithmicFlux = std::log10(1.0 + rawMinimum);
    const double maximumLogarithmicFlux = std::log10(1.0 + rawMaximum);
    const double inverseLogarithmicSpan = (maximumLogarithmicFlux - minimumLogarithmicFlux) > 1.0e-12
                                              ? (1.0 / (maximumLogarithmicFlux - minimumLogarithmicFlux))
                                              : 0.0;
    const double inverseLinearSpan = span > 1.0e-12 ? (1.0 / span) : 0.0;

    const auto mapFluxFraction = [&](double flux) noexcept -> double {
        if (useLogarithmicTransfer) {
            return inverseLogarithmicSpan > 0.0
                       ? std::clamp((std::log10(1.0 + flux) - minimumLogarithmicFlux) * inverseLogarithmicSpan, 0.0,
                                    1.0)
                       : 0.5;
        }
        return inverseLinearSpan > 0.0 ? std::clamp((flux - rawMinimum) * inverseLinearSpan, 0.0, 1.0) : 0.5;
    };

    for (std::size_t cellIndex = 0U; cellIndex < surfaceHeatFluxWattsPerSquareMeter.size(); ++cellIndex) {
        const double rawFlux = surfaceHeatFluxWattsPerSquareMeter[cellIndex];
        const double flux = std::isfinite(rawFlux) ? std::max(0.0, rawFlux) : 0.0;
        const glm::vec3 color = detail::sampleColorStops(stops, mapFluxFraction(flux));
        layer.colorsAndScalars[cellIndex] = glm::vec4{color, static_cast<float>(flux)};
    }
    if (useLogarithmicTransfer && span > 1.0e-12) {
        for (std::size_t swatchIndex = 0U; swatchIndex < diagnosticLegendSwatchCount; ++swatchIndex) {
            const double fraction =
                static_cast<double>(swatchIndex) / static_cast<double>(diagnosticLegendSwatchCount - 1U);
            const double legendFlux = rawMinimum + fraction * span;
            layer.legendSwatchColors[swatchIndex] = detail::sampleColorStops(stops, mapFluxFraction(legendFlux));
        }
    }
    return layer;
}

DiagnosticSurfaceLayerData buildLowerCrustBasaltDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    const std::span<const float> fieldValues =
        crustalSurface != nullptr
            ? std::span<const float>(
                  crustalSurface->layerThicknessMeters[simulation::crustalSurface::lowerCrustLayerIndex])
            : std::span<const float>{};
    return buildScaledCrustalFieldLayer("Lower crust (basalt)", "km", fieldValues, cellCount, 1.0e-3, false,
                                        ScalarDiagnosticPalette::BasaltCrust);
}

DiagnosticSurfaceLayerData buildUpperCrustFelsicDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    const std::span<const float> fieldValues =
        crustalSurface != nullptr
            ? std::span<const float>(
                  crustalSurface->layerThicknessMeters[simulation::crustalSurface::upperCrustLayerIndex])
            : std::span<const float>{};
    return buildScaledCrustalFieldLayer("Upper crust (felsic)", "km", fieldValues, cellCount, 1.0e-3, false,
                                        ScalarDiagnosticPalette::FelsicCrust);
}

DiagnosticSurfaceLayerData buildThermalLithosphereDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    const std::span<const float> fieldValues =
        crustalSurface != nullptr ? std::span<const float>(crustalSurface->thermalLithosphereThicknessMeters)
                                  : std::span<const float>{};
    return buildScaledCrustalFieldLayer("Thermal lithosphere", "km", fieldValues, cellCount, 1.0e-3, false,
                                        ScalarDiagnosticPalette::LithosphereThickness);
}

DiagnosticSurfaceLayerData buildPlasticDamageDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    const std::span<const float> fieldValues =
        crustalSurface != nullptr ? std::span<const float>(crustalSurface->plasticDamage) : std::span<const float>{};
    return buildScaledCrustalFieldLayer("Plastic damage", "", fieldValues, cellCount, 1.0, true,
                                        ScalarDiagnosticPalette::StrainAndDamage);
}

DiagnosticSurfaceLayerData buildCratonicKeelDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    const std::span<const float> fieldValues =
        crustalSurface != nullptr ? std::span<const float>(crustalSurface->depletedMantleKeelThicknessMeters)
                                  : std::span<const float>{};
    return buildScaledCrustalFieldLayer("Cratonic keel", "km", fieldValues, cellCount, 1.0e-3, false,
                                        ScalarDiagnosticPalette::CratonicKeel);
}

DiagnosticSurfaceLayerData buildSlabPullDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount) {
    const std::span<const float> fieldValues =
        crustalSurface != nullptr
            ? std::span<const float>(crustalSurface->subductedSlabNegativeBuoyancyKilogramsPerSquareMeter)
            : std::span<const float>{};
    return buildScaledCrustalFieldLayer("Slab pull load", "t/m^2", fieldValues, cellCount, 1.0e-3, false,
                                        ScalarDiagnosticPalette::SlabPull);
}

DiagnosticSurfaceLayerData buildMantleFlowDiagnosticLayer(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mantleMapping,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasValidMantleHorizontalVelocityField(surfaceGrid, mantleGrid, mantleMapping, tectonicSurface)) {
        return buildHorizontalMotionDiagnosticLayer("Mantle convection", {}, {}, cellCount);
    }
    if (!usesBarycentricMantleVelocityMapping(surfaceGrid, mantleGrid, mantleMapping)) {
        return buildHorizontalMotionDiagnosticLayer(
            "Mantle convection", tectonicSurface->mantleHorizontalVelocityEastMetersPerSecond,
            tectonicSurface->mantleHorizontalVelocityNorthMetersPerSecond, cellCount);
    }
    const std::vector<glm::dvec3> mantleVelocityVectors =
        reconstructMantleColumnVelocityVectors3D(mantleGrid, *tectonicSurface);
    std::vector<float> surfaceEastMetersPerSecond(cellCount, 0.0f);
    std::vector<float> surfaceNorthMetersPerSecond(cellCount, 0.0f);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto [eastVelocity, northVelocity] = evaluateMappedMantleVelocityEastNorthAtSurfaceCell(
            surfaceGrid, mantleVelocityVectors, *mantleMapping, cellIndex);
        surfaceEastMetersPerSecond[cellIndex] = eastVelocity;
        surfaceNorthMetersPerSecond[cellIndex] = northVelocity;
    }
    return buildHorizontalMotionDiagnosticLayer("Mantle convection", surfaceEastMetersPerSecond,
                                                surfaceNorthMetersPerSecond, cellCount);
}

} // namespace derivean::engine::surfaceExplorer
