#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "mantle-slice/fn/MantleSlice.hpp"
#include "planet-surface-map/constant/MaterialQuantities.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render::world {

[[nodiscard]] inline bool isHydrostaticLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::Gravity || mode == Mode::Pressure;
}

[[nodiscard]] inline const MaterialQuantity* materialQuantity(
    engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    const auto found = std::ranges::find(materialQuantities, mode, &MaterialQuantity::mode);
    return found == materialQuantities.end() ? nullptr : &*found;
}

[[nodiscard]] inline bool isMaterialLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    return mode == engine::camera::OrbitalDiagnosticOverlayMode::Material || materialQuantity(mode);
}

[[nodiscard]] inline bool isSilicateLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    const auto* quantity = materialQuantity(mode);
    return quantity && quantity->requiresPressure;
}

[[nodiscard]] inline bool isMantleLayer(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Mode::MantleFlow || mode == Mode::MixingHeat;
}

[[nodiscard]] inline bool requiresHydrostaticProfile(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    return isHydrostaticLayer(mode) || isSilicateLayer(mode) || isMantleLayer(mode);
}

[[nodiscard]] inline bool usesVolumeDepth(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    return mode == engine::camera::OrbitalDiagnosticOverlayMode::CellVolume || isMaterialLayer(mode) ||
           isHydrostaticLayer(mode) || isMantleLayer(mode);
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
    case Mode::MantleFlow:
        return &map.radialVelocity;
    case Mode::MixingHeat:
        return &map.mixingHeat;
    case Mode::Gravity:
        return &map.gravity;
    case Mode::Pressure:
        return &map.pressure;
    case Mode::SolarIrradiance:
        return &map.solarIrradiance;
    case Mode::SolarEnergy:
        return &map.solarEnergy;
    default:
        const auto* quantity = materialQuantity(mode);
        return quantity ? &(map.*quantity->layer) : nullptr;
    }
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

[[nodiscard]] inline bool hasMantleLayers(const PlanetSurfaceMap& map) noexcept {
    return map.grid && map.mantleFlow && engine::coversMantleGrid(*map.mantleFlow, *map.grid) &&
           hasHydrostaticLayers(map) && map.meltingInterval && !map.temperature.hasUndefinedValues &&
           map.mixingHeat.durationSeconds == map.mantleFlow->durationSeconds &&
           coversPlanetGrid(map.radialVelocity, *map.grid) && coversPlanetGrid(map.mixingHeat, *map.grid);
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
    if (isMantleLayer(mode)) {
        return hasMantleLayers(map) ? layer : nullptr;
    }
    if (requiresHydrostaticProfile(mode) && !hasHydrostaticLayers(map)) {
        return nullptr;
    }
    return isHydrostaticLayer(mode) || coversPlanetGrid(*layer, *map.grid) ? layer : nullptr;
}

// Crossing a mantle boundary from the depth controls keeps the controls and shows what occupies the new slice.
[[nodiscard]] inline engine::camera::OrbitalDiagnosticOverlayMode availableDepthLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    return isMantleLayer(mode) && !hasMantleLayers(map) ? engine::camera::OrbitalDiagnosticOverlayMode::Material : mode;
}

} // namespace derivean::render::world
