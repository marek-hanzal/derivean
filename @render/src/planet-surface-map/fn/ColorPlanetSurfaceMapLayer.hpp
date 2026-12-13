#pragma once

#include "camera/fn/IsMaterialLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::render::world {

inline void colorPlanetSurfaceMapLayer(PlanetSurfaceMapLayer& layer,
                                       engine::camera::OrbitalDiagnosticOverlayMode mode) {
    layer.partialCoverage = false;
    layer.minimum = std::numeric_limits<double>::infinity();
    layer.maximum = -layer.minimum;
    for (double value : layer.values) {
        if (std::isfinite(value)) {
            layer.minimum = std::min(layer.minimum, value);
            layer.maximum = std::max(layer.maximum, value);
        } else {
            layer.partialCoverage = true;
        }
    }
    if (layer.minimum > layer.maximum || (layer.partialCoverage && !engine::camera::isMaterialLayer(mode))) {
        layer.values.clear();
        layer.colors.clear();
        layer.minimum = layer.maximum = 0.0;
        layer.partialCoverage = false;
        return;
    }
    layer.colors.resize(layer.values.size());
    const auto [lowerBound, upperBound] =
        surfaceMapScaleBounds(mode, layer.minimum, layer.maximum, layer.displayResolution);
    for (std::size_t cellIndex = 0U; cellIndex < layer.values.size(); ++cellIndex) {
        if (!std::isfinite(layer.values[cellIndex])) {
            layer.colors[cellIndex] = {0.24f, 0.24f, 0.24f, 1.0f};
            continue;
        }
        const double fraction = upperBound > lowerBound
                                    ? (layer.values[cellIndex] - lowerBound) / (upperBound - lowerBound)
                                    : constantSurfaceMapFraction(mode);
        layer.colors[cellIndex] = {surfaceMapColor(fraction, mode), 1.0f};
    }
}

} // namespace derivean::render::world
