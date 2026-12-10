#pragma once

#include "ui/overlay/type/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 9> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-thermal-state", engine::camera::OrbitalDiagnosticOverlayMode::ThermalState},
    {"overlay-cooling-relief", engine::camera::OrbitalDiagnosticOverlayMode::CoolingRelief},
    {"overlay-lid-load", engine::camera::OrbitalDiagnosticOverlayMode::LidLoad},
    {"overlay-geothermal-heat-flux", engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux},
    {"overlay-mantle-potential-temperature", engine::camera::OrbitalDiagnosticOverlayMode::MantlePotentialTemperature},
    {"overlay-mantle-convection", engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection},
    {"overlay-tectonic-plates", engine::camera::OrbitalDiagnosticOverlayMode::TectonicPlates},
    {"overlay-lithosphere-stress", engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress},
}};

} // namespace derivean::application::ui
