#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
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
    if (mode == CrustType) {
        return available(map.crustType);
    }
    if (mode == CrustThickness) {
        return available(map.crustThickness);
    }
    if (mode == CrustAge) {
        return available(map.crustAge);
    }
    if (mode == CrustTemperature) {
        return available(map.crustTemperature);
    }
    if (mode == CrustRadiogenicHeat) {
        return available(map.crustRadiogenicHeat);
    }
    if (mode == Elevation) {
        return available(map.elevation);
    }
    if (mode == MohoDepth) {
        return available(map.mohoDepth);
    }
    return nullptr;
}

} // namespace derivean::render::world
