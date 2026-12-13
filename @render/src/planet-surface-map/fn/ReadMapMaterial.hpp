#pragma once

#include "material-slice/schema/MaterialReading.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <cmath>

namespace derivean::render::world {

[[nodiscard]] inline std::optional<simulation::planet::SilicateThermalState> readMapSilicate(
    const PlanetSurfaceMap& map, std::size_t cell) {
    if (map.hydrostatics && map.meltingInterval && cell < map.temperature.values.size() &&
        cell < map.meltFraction.values.size() && std::isfinite(map.temperature.values[cell]) &&
        std::isfinite(map.meltFraction.values[cell])) {
        return simulation::planet::SilicateThermalState{map.temperature.values[cell], map.meltFraction.values[cell],
                                                        map.meltingInterval->solidusKelvin,
                                                        map.meltingInterval->liquidusKelvin};
    }
    return std::nullopt;
}

[[nodiscard]] inline engine::MaterialReading readMapMaterial(const PlanetSurfaceMap& map, std::size_t cell) {
    if (cell >= map.material.values.size() || cell >= map.density.values.size() ||
        cell >= map.specificInternalEnergy.values.size() || cell >= map.energyDeviation.values.size()) {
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
    if (std::isfinite(map.energyDeviation.values[cell])) {
        reading.specificEnergyDeviationJoulesPerKilogram = map.energyDeviation.values[cell];
    }
    reading.silicate = readMapSilicate(map, cell);
    return reading;
}

} // namespace derivean::render::world
