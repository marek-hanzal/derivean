#pragma once

#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::render::world {

inline void colorPlanetSurfaceMapLayer(PlanetSurfaceMapLayer& layer,
                                       engine::camera::OrbitalDiagnosticOverlayMode mode) {
    layer.minimum = std::numeric_limits<double>::infinity();
    layer.maximum = -layer.minimum;
    for (double value : layer.values) {
        if (!std::isfinite(value)) {
            layer.values.clear();
            layer.colors.clear();
            layer.minimum = layer.maximum = 0.0;
            return;
        }
        layer.minimum = std::min(layer.minimum, value);
        layer.maximum = std::max(layer.maximum, value);
    }
    if (layer.values.empty()) {
        layer.minimum = layer.maximum = 0.0;
    }
    layer.colors.resize(layer.values.size());
    const auto [lowerBound, upperBound] = surfaceMapScaleBounds(mode, layer.minimum, layer.maximum);
    for (std::size_t cellIndex = 0U; cellIndex < layer.values.size(); ++cellIndex) {
        const double fraction = upperBound > lowerBound
                                    ? (layer.values[cellIndex] - lowerBound) / (upperBound - lowerBound)
                                    : constantSurfaceMapFraction(mode, lowerBound);
        layer.colors[cellIndex] = {surfaceMapColor(fraction, mode), 1.0f};
    }
}

} // namespace derivean::render::world
