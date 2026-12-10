#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    const auto available = [](const PlanetSurfaceMapLayer& layer) noexcept -> const PlanetSurfaceMapLayer* {
        return (!layer.values.empty() && !layer.colors.empty()) ? &layer : nullptr;
    };
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    if (mode == ThermalState) {
        return available(map.temperature);
    }
    if (mode == CoolingRelief) {
        return available(map.elevation);
    }
    if (mode == LidLoad) {
        return available(map.lidLoad);
    }
    if (mode == GeothermalHeatFlux) {
        return available(map.geothermalHeatFlux);
    }
    if (mode == MantlePotentialTemperature) {
        return available(map.mantlePotentialTemperature);
    }
    if (mode == MantleConvection) {
        return available(map.mantleConvection);
    }
    if (mode == TectonicPlates) {
        return available(map.tectonicPlates);
    }
    if (mode == LithosphereStress) {
        return available(map.lithosphereStress);
    }
    return nullptr;
}

} // namespace derivean::render::world
