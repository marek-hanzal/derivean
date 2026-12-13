#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <cmath>

namespace derivean::render::world {

[[nodiscard]] inline bool isHydrostaticLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::Gravity || mode == Mode::Pressure;
}

[[nodiscard]] inline bool isMaterialLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::Material || mode == Mode::Density || mode == Mode::SpecificInternalEnergy ||
           mode == Mode::EnergyDeviation;
}

[[nodiscard]] inline bool usesVolumeDepth(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    return mode == engine::camera::OrbitalDiagnosticOverlayMode::CellVolume || isMaterialLayer(mode) ||
           isHydrostaticLayer(mode);
}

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
    case Mode::CellArea:
        return &map.cellArea;
    case Mode::CellVolume:
        return &map.cellVolume;
    case Mode::Material:
        return &map.material;
    case Mode::Density:
        return &map.density;
    case Mode::SpecificInternalEnergy:
        return &map.specificInternalEnergy;
    case Mode::EnergyDeviation:
        return &map.energyDeviation;
    case Mode::Gravity:
        return &map.gravity;
    case Mode::Pressure:
        return &map.pressure;
    case Mode::SolarIrradiance:
        return &map.solarIrradiance;
    case Mode::SolarEnergy:
        return &map.solarEnergy;
    }
    return nullptr;
}

[[nodiscard]] inline bool hasHydrostaticLayers(const PlanetSurfaceMap& map) noexcept {
    if (!map.grid || !map.inventory || map.inventory->grid != map.grid || !map.hydrostaticProfile ||
        !map.hydrostatics) {
        return false;
    }
    const auto& selected = map.hydrostatics->selected;
    const auto matches = [](const PlanetSurfaceMapLayer& layer, double value) {
        return layer.values.size() == 1 && layer.colors.size() == 1 && layer.values.front() == value;
    };
    return matches(map.gravity, selected.gravityMetersPerSecondSquared) &&
           matches(map.pressure, selected.pressurePascals);
}

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    if (mode == engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy &&
        (!std::isfinite(map.solarEnergy.durationSeconds) || map.solarEnergy.durationSeconds <= 0.0)) {
        return nullptr;
    }
    const auto* layer = planetSurfaceMapLayer(map, mode);
    if (!layer || !map.grid || map.grid->totalCellCount == 0U) {
        return nullptr;
    }
    const bool complete = isHydrostaticLayer(mode) ? hasHydrostaticLayers(map) : coversPlanetGrid(*layer, *map.grid);
    return complete ? layer : nullptr;
}

} // namespace derivean::render::world
