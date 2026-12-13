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

[[nodiscard]] inline const PlanetSurfaceMapLayer* planetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    switch (mode) {
    case Mode::NaturalSurface:
        return nullptr;
    case Mode::FreeSurface:
        return &map.freeSurface;
    case Mode::CellArea:
        return &map.cellArea;
    case Mode::SpecificInternalEnergy:
        return &map.materialSlice.specificInternalEnergy;
    case Mode::Pressure:
        return &map.materialSlice.pressure;
    case Mode::PressureAnomaly:
        return &map.materialSlice.pressureAnomaly;
    case Mode::FlowSpeed:
        return &map.materialSlice.flowSpeed;
    case Mode::Density:
        return &map.materialSlice.density;
    case Mode::AdvectedMass:
        return &map.materialSlice.advectedMass;
    case Mode::CellVolume:
        return &map.cellVolume;
    case Mode::SurfaceContactTemperature:
        return &map.surfaceContactTemperature;
    case Mode::SilicateVapor:
        return &map.silicateVapor;
    case Mode::MagmaTemperature:
        return &map.magmaTemperature;
    case Mode::MagmaBuoyancy:
        return &map.magmaBuoyancy;
    case Mode::MeltFraction:
        return &map.meltFraction;
    case Mode::SolarIrradiance:
        return &map.solarIrradiance;
    case Mode::SolarEnergy:
        return &map.solarEnergy;
    }
    return nullptr;
}

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    if (mode == engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy &&
        (!std::isfinite(map.solarEnergy.durationSeconds) || map.solarEnergy.durationSeconds <= 0.0)) {
        return nullptr;
    }
    const auto* layer = planetSurfaceMapLayer(map, mode);
    return layer && map.grid && coversPlanetGrid(*layer, *map.grid) ? layer : nullptr;
}

} // namespace derivean::render::world
