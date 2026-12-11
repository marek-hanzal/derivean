#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    if (mode == engine::camera::OrbitalDiagnosticOverlayMode::CellArea && map.grid && map.grid->totalCellCount > 0U &&
        map.cellArea.values.size() == map.grid->totalCellCount &&
        map.cellArea.colors.size() == map.grid->totalCellCount) {
        return &map.cellArea;
    }
    return nullptr;
}

} // namespace derivean::render::world
