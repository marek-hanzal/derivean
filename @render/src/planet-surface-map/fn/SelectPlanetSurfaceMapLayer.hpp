#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (!map.grid || map.grid->totalCellCount == 0U || (mode != Mode::CellArea && mode != Mode::SolarIrradiance)) {
        return nullptr;
    }
    const auto& layer = mode == Mode::SolarIrradiance ? map.solarIrradiance : map.cellArea;
    if (layer.values.size() != map.grid->totalCellCount || layer.colors.size() != map.grid->totalCellCount) {
        return nullptr;
    }
    return &layer;
}

} // namespace derivean::render::world
