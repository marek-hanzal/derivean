#pragma once

#include "ui/overlay/type/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 8> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-crust-lithosphere", engine::camera::OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness},
    {"overlay-thermal-state", engine::camera::OrbitalDiagnosticOverlayMode::ThermalState},
    {"overlay-bulk-density", engine::camera::OrbitalDiagnosticOverlayMode::BulkDensity},
    {"overlay-crust-age", engine::camera::OrbitalDiagnosticOverlayMode::CrustAge},
    {"overlay-geothermal-flux", engine::camera::OrbitalDiagnosticOverlayMode::GeothermalFlux},
    {"overlay-cooling-relief", engine::camera::OrbitalDiagnosticOverlayMode::CoolingRelief},
    {"overlay-lid-load", engine::camera::OrbitalDiagnosticOverlayMode::LidLoad},
}};

} // namespace derivean::application::ui
