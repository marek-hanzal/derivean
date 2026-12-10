#pragma once

#include "ui/overlay/type/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 6> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-thermal-state", engine::camera::OrbitalDiagnosticOverlayMode::ThermalState},
    {"overlay-cooling-relief", engine::camera::OrbitalDiagnosticOverlayMode::CoolingRelief},
    {"overlay-lid-load", engine::camera::OrbitalDiagnosticOverlayMode::LidLoad},
    {"overlay-geothermal-heat-flux", engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux},
    {"overlay-mantle-potential-temperature", engine::camera::OrbitalDiagnosticOverlayMode::MantlePotentialTemperature},
}};

} // namespace derivean::application::ui
