#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double minimumNegativeHypsometricScaleMeters = -1500.0;
constexpr double minimumPositiveHypsometricScaleMeters = 2500.0;

struct HypsometricColorStop {
    double normalizedPosition = 0.0;
    glm::vec3 colorRgb{};
};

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
    const double negativeBoundMeters =
        std::min(computeQuantileValue(finiteValues, 0.01), minimumNegativeHypsometricScaleMeters);
    const double positiveBoundMeters =
        std::max(computeQuantileValue(finiteValues, 0.995), minimumPositiveHypsometricScaleMeters);

    layer.colorsAndScalars.resize(values.size());
    for (std::size_t cellIndex = 0U; cellIndex < values.size(); ++cellIndex) {
        const double rawValue = std::isfinite(values[cellIndex]) ? values[cellIndex] : 0.0;
        const double normalized =
            normalizeSeaLevelAnchoredElevation(rawValue, negativeBoundMeters, positiveBoundMeters);
        layer.colorsAndScalars[cellIndex] =
            glm::vec4{sampleSeaLevelHypsometricColor(normalized), static_cast<float>(rawValue)};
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
        layer.colorsAndScalars[cellIndex] =
            glm::vec4{detail::sampleColorStops(stops, normalized), static_cast<float>(rawValue)};
    }
    return layer;
}

DiagnosticSurfaceLayerData buildElevationDiagnosticLayer(std::span<const double> elevationsMeters) {
    return buildScalarDiagnosticLayer("Elevation", "m", elevationsMeters,
                                      ScalarDiagnosticPalette::HypsometricElevation);
}

DiagnosticSurfaceLayerData buildHeatFluxDiagnosticLayer(std::span<const double> surfaceHeatFluxWattsPerSquareMeter) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = "Surface heat flux";
    layer.unit = "W/m^2";
    const auto stops = detail::selectPaletteStops(ScalarDiagnosticPalette::Thermal);
    detail::fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (surfaceHeatFluxWattsPerSquareMeter.empty()) {
        return layer;
    }

    layer.colorsAndScalars.assign(surfaceHeatFluxWattsPerSquareMeter.size(), glm::vec4{stops.front(), 0.0f});
    double rawMinimum = 0.0;
    double rawMaximum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < surfaceHeatFluxWattsPerSquareMeter.size(); ++cellIndex) {
        const double rawFlux = surfaceHeatFluxWattsPerSquareMeter[cellIndex];
        const double flux = std::isfinite(rawFlux) ? std::max(0.0, rawFlux) : 0.0;
        if (cellIndex == 0U) {
            rawMinimum = flux;
            rawMaximum = flux;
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
        layer.colorsAndScalars[cellIndex] =
            glm::vec4{detail::sampleColorStops(stops, mapFluxFraction(flux)), static_cast<float>(flux)};
    }
    if (useLogarithmicTransfer && span > 1.0e-12) {
        for (std::size_t swatchIndex = 0U; swatchIndex < diagnosticLegendSwatchCount; ++swatchIndex) {
            const double fraction =
                static_cast<double>(swatchIndex) / static_cast<double>(diagnosticLegendSwatchCount - 1U);
            layer.legendSwatchColors[swatchIndex] =
                detail::sampleColorStops(stops, mapFluxFraction(rawMinimum + fraction * span));
        }
    }
    return layer;
}

} // namespace derivean::engine::surfaceExplorer
