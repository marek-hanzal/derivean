#pragma once

#include "ui/overlay/schema/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 14> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-thermal-state", engine::camera::OrbitalDiagnosticOverlayMode::ThermalState},
    {"overlay-elevation", engine::camera::OrbitalDiagnosticOverlayMode::Elevation},
    {"overlay-geothermal-heat-flux", engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux},
    {"overlay-mantle-potential-temperature", engine::camera::OrbitalDiagnosticOverlayMode::MantlePotentialTemperature},
    {"overlay-mantle-convection", engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection},
    {"overlay-tectonic-plates", engine::camera::OrbitalDiagnosticOverlayMode::TectonicPlates},
    {"overlay-lithosphere-stress", engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress},
    {"overlay-crust-type", engine::camera::OrbitalDiagnosticOverlayMode::CrustType},
    {"overlay-crust-thickness", engine::camera::OrbitalDiagnosticOverlayMode::CrustThickness},
    {"overlay-crust-age", engine::camera::OrbitalDiagnosticOverlayMode::CrustAge},
    {"overlay-crust-temperature", engine::camera::OrbitalDiagnosticOverlayMode::CrustTemperature},
    {"overlay-crust-radiogenic-heat", engine::camera::OrbitalDiagnosticOverlayMode::CrustRadiogenicHeat},
    {"overlay-moho-depth", engine::camera::OrbitalDiagnosticOverlayMode::MohoDepth},
}};

} // namespace derivean::application::ui
