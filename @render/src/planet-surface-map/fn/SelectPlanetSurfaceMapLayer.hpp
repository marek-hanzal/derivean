#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    if (mode == ThermalState) {
        return &map.temperature;
    }
    if (mode == CoolingRelief) {
        return &map.elevation;
    }
    if (mode == LidLoad) {
        return &map.lidLoad;
    }
    if (mode == GeothermalHeatFlux) {
        return &map.geothermalHeatFlux;
    }
    if (mode == MantlePotentialTemperature) {
        return &map.mantlePotentialTemperature;
    }
    if (mode == MantleConvection) {
        return &map.mantleConvection;
    }
    return nullptr;
}

} // namespace derivean::render::world
