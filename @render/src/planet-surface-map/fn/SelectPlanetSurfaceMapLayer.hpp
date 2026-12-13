#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <cmath>

namespace derivean::render::world {

[[nodiscard]] inline bool isEmptyPlanetSurfaceMapLayer(const PlanetSurfaceMapLayer& layer) noexcept {
    return layer.durationSeconds == 0.0 && layer.values.empty() && layer.colors.empty();
}

[[nodiscard]] inline bool coversPlanetGrid(const PlanetSurfaceMapLayer& layer,
                                           const ::derivean::world::WorldGrid& grid) noexcept {
    return grid.totalCellCount != 0U && layer.values.size() == grid.totalCellCount &&
           layer.colors.size() == grid.totalCellCount;
}

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto selected = [&](const PlanetSurfaceMapLayer& layer) {
        return map.grid && coversPlanetGrid(layer, *map.grid) ? &layer : nullptr;
    };
    switch (mode) {
    case Mode::NaturalSurface:
        return nullptr;
    case Mode::FreeSurface:
        return selected(map.freeSurface);
    case Mode::CellArea:
        return selected(map.cellArea);
    case Mode::SpecificInternalEnergy:
        return selected(map.materialSlice.specificInternalEnergy);
    case Mode::Pressure:
        return selected(map.materialSlice.pressure);
    case Mode::PressureAnomaly:
        return selected(map.materialSlice.pressureAnomaly);
    case Mode::FlowSpeed:
        return selected(map.materialSlice.flowSpeed);
    case Mode::Density:
        return selected(map.materialSlice.density);
    case Mode::CellVolume:
        return selected(map.cellVolume);
    case Mode::SurfaceContactTemperature:
        return selected(map.surfaceContactTemperature);
    case Mode::SilicateVapor:
        return selected(map.silicateVapor);
    case Mode::MagmaTemperature:
        return selected(map.magmaTemperature);
    case Mode::MagmaBuoyancy:
        return selected(map.magmaBuoyancy);
    case Mode::MeltFraction:
        return selected(map.meltFraction);
    case Mode::SolarIrradiance:
        return selected(map.solarIrradiance);
    case Mode::SolarEnergy:
        if (!std::isfinite(map.solarEnergy.durationSeconds) || map.solarEnergy.durationSeconds <= 0.0) {
            return nullptr;
        }
        return selected(map.solarEnergy);
    }
    return nullptr;
}

} // namespace derivean::render::world
