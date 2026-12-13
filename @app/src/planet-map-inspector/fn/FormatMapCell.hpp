#pragma once

#include "planet-map-inspector/fn/FormatHydrostaticReading.hpp"
#include "planet-map-inspector/fn/FormatMantleReading.hpp"
#include "planet-map-inspector/fn/FormatMaterialReading.hpp"
#include "planet-map-inspector/fn/FormatSolarEnergy.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"

#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

inline std::string formatCellValue(engine::camera::OrbitalDiagnosticOverlayMode mode, double value) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (!std::isfinite(value)) {
        return "Unavailable";
    }
    switch (mode) {
    case Mode::Gravity:
        return formatGravity(value);
    case Mode::Pressure:
        return formatPressure(value);
    case Mode::Density:
        return formatDensity(value);
    case Mode::SpecificInternalEnergy:
        return formatSpecificInternalEnergy(value);
    case Mode::EnergyDeviation:
        return formatEnergyDeviation(value);
    case Mode::Temperature:
        return formatTemperature(value);
    case Mode::MeltFraction:
        return formatMeltFraction(value);
    case Mode::ShearStrength:
        return formatSupportValue(value, 1.e6, "MPa");
    case Mode::ShellThickness:
        return formatSupportValue(value, 1.e3, "km");
    case Mode::MantleFlow:
        return formatSignedMantleValue(value, "m/s");
    case Mode::MixingHeat:
        return formatSignedMantleValue(value, "J");
    case Mode::Relief:
    case Mode::SurfaceHeight:
        return value == 0. ? "0 m" : std::format("{:+.4g} m", value);
    case Mode::CellVolume:
        return std::format("{:.5g} km³", value * 1.0e-9);
    case Mode::SolarEnergy:
        return formatSolarEnergy(value);
    case Mode::SolarIrradiance:
        return std::format("{:.2f} W/m²", value);
    case Mode::CellArea:
        return std::format("{:.0f} km²", value);
    case Mode::Material:
    case Mode::Lava:
    case Mode::Magma:
    case Mode::Plates:
    case Mode::Faults:
    case Mode::NaturalSurface:
        return {};
    }
    return {};
}

inline std::string selectedCellLabel(const render::world::PlanetSurfaceMap& map,
                                     const render::world::PlanetSurfaceMapLayer& layer,
                                     engine::camera::OrbitalDiagnosticOverlayMode mode, std::size_t cell) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (render::world::isHydrostaticLayer(mode)) {
        return "All cells · " + formatCellValue(mode, layer.values.front());
    }
    if (cell >= layer.values.size()) {
        return {};
    }
    const double value = layer.values[cell];
    if (mode == Mode::SurfaceHeight || mode == Mode::Relief) {
        return std::format("Cell {} · {}", cell, formatSurfaceHeight(value));
    }
    if (render::world::isMantleLayer(mode)) {
        if (!std::isfinite(value)) {
            return std::format("Cell {} · Empty", cell);
        }
        return formatMantleCell(mode, cell, value);
    }
    if (mode == Mode::ShearStrength) {
        return std::format("Cell {} · {}", cell, std::isfinite(value) ? formatCellValue(mode, value) : "No reading");
    }
    if (render::world::isSilicateLayer(mode)) {
        const auto reading = render::world::readMapMaterial(map, cell);
        if (!reading.silicate) {
            return std::format("Cell {} · {} · {}", cell, materialLabel(reading.state, reading.identity),
                               formatPressure(map.hydrostatics->selected.pressurePascals));
        }
        return std::format("Cell {} · {} · {} melt", cell, formatTemperature(reading.silicate->temperatureKelvin),
                           formatMeltFraction(reading.silicate->meltMassFraction));
    }
    if (mode == Mode::Material || mode == Mode::EnergyDeviation || !std::isfinite(value) ||
        (mode == Mode::Density && value == 0.)) {
        const auto reading = render::world::readMapMaterial(map, cell);
        const auto name = materialLabel(reading.state, reading.identity);
        if (reading.state == world::MaterialState::Empty && mode != Mode::Material) {
            return std::format("Cell {} · {} · {}", cell, name, mode == Mode::Density ? "0 kg/m³" : "Undefined");
        }
        if (mode == Mode::EnergyDeviation && reading.specificInternalEnergyJoulesPerKilogram) {
            return std::format("Cell {} · {} · {}", cell, name,
                               std::isfinite(value) ? formatEnergyDeviation(value) : "No reference");
        }
        return std::format("Cell {} · {}", cell, name);
    }
    return std::format("Cell {} · {}", cell, formatCellValue(mode, value));
}

} // namespace derivean::application::ui
