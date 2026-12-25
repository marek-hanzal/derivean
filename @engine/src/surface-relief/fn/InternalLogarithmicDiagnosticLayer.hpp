#pragma once

#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"
#include "surface-relief/schema/DiagnosticSurfaceLayerData.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/vec4.hpp>
#include <span>
#include <string>
#include <utility>

namespace derivean::engine::surfaceExplorer::detail {

// Shared logarithmic non-negative scalar diagnostic layer encoder (stops[0] = exact zero, stops[1..] = active range).
[[nodiscard]] inline DiagnosticSurfaceLayerData buildLogarithmicNonNegativeLayer(std::string label, std::string unit,
                                                                                 std::span<const double> values,
                                                                                 ScalarDiagnosticPalette palette) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    const auto stops = selectPaletteStops(palette);
    fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (values.empty()) {
        return layer;
    }
    layer.colorsAndScalars.assign(values.size(), glm::vec4{stops.front(), 0.0f});

    double maximumValue = 0.0;
    for (const double rawValue : values) {
        if (std::isfinite(rawValue) && rawValue > 0.0) {
            maximumValue = std::max(maximumValue, rawValue);
        }
    }
    layer.minimumValue = 0.0;
    layer.maximumValue = maximumValue;
    if (!(maximumValue > 1.0e-9)) {
        return layer;
    }

    const auto activeStops = stops.subspan(1U);
    const double maximumLogValue = std::log10(1.0 + maximumValue);
    const double inverseLogSpan = maximumLogValue > 1.0e-12 ? (1.0 / maximumLogValue) : 0.0;
    const std::size_t swatchCount = layer.legendSwatchColors.size();
    layer.legendSwatchColors[0U] = stops.front();
    for (std::size_t swatchIndex = 1U; swatchIndex < swatchCount; ++swatchIndex) {
        const double swatchValue =
            maximumValue * (static_cast<double>(swatchIndex) / static_cast<double>(swatchCount - 1U));
        const double normalized = std::clamp(std::log10(1.0 + swatchValue) * inverseLogSpan, 0.0, 1.0);
        layer.legendSwatchColors[swatchIndex] = sampleColorStops(activeStops, normalized);
    }
    for (std::size_t cellIndex = 0U; cellIndex < values.size(); ++cellIndex) {
        const double value = (std::isfinite(values[cellIndex]) && values[cellIndex] > 0.0) ? values[cellIndex] : 0.0;
        if (value > 0.0) {
            const double normalized = std::clamp(std::log10(1.0 + value) * inverseLogSpan, 0.0, 1.0);
            layer.colorsAndScalars[cellIndex] =
                glm::vec4{sampleColorStops(activeStops, normalized), static_cast<float>(value)};
        }
    }
    return layer;
}

} // namespace derivean::engine::surfaceExplorer::detail
