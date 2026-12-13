#pragma once

#include "material-slice/schema/MaterialReading.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <cmath>

namespace derivean::render::world {

[[nodiscard]] inline engine::MaterialReading readMapMaterial(const PlanetSurfaceMap& map, std::size_t cell) {
    if (cell >= map.material.values.size() || cell >= map.density.values.size() ||
        cell >= map.specificInternalEnergy.values.size()) {
        return {};
    }
    const auto& swatch = map.materialLegend.at(static_cast<std::size_t>(map.material.values[cell]));
    engine::MaterialReading reading{swatch.state, swatch.identity};
    if (std::isfinite(map.density.values[cell])) {
        reading.densityKilogramsPerCubicMeter = map.density.values[cell];
    }
    if (std::isfinite(map.specificInternalEnergy.values[cell])) {
        reading.specificInternalEnergyJoulesPerKilogram = map.specificInternalEnergy.values[cell];
    }
    return reading;
}

} // namespace derivean::render::world
