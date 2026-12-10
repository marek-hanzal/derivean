#pragma once

#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::render::world {

inline void colorSequentialPlanetSurfaceMapLayer(PlanetSurfaceMapLayer& layer) {
    layer.colors.resize(layer.values.size());
    if (layer.values.empty()) {
        layer.minimum = 0.0;
        layer.maximum = 0.0;
        return;
    }
    const auto [minimumValue, maximumValue] = std::ranges::minmax(layer.values);
    layer.minimum = minimumValue;
    layer.maximum = maximumValue;
    for (std::size_t cellIndex = 0U; cellIndex < layer.values.size(); ++cellIndex) {
        const double fraction = maximumValue > minimumValue
                                    ? (layer.values[cellIndex] - minimumValue) / (maximumValue - minimumValue)
                                    : 0.5;
        layer.colors[cellIndex] = {surfaceMapColor(fraction), 1.0f};
    }
}

} // namespace derivean::render::world
