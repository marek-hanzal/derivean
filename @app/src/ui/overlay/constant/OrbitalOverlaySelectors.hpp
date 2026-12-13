#pragma once

#include "ui/overlay/schema/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 17> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-free-surface", engine::camera::OrbitalDiagnosticOverlayMode::FreeSurface},
    {"overlay-magma-temperature", engine::camera::OrbitalDiagnosticOverlayMode::MagmaTemperature},
    {"overlay-magma-buoyancy", engine::camera::OrbitalDiagnosticOverlayMode::MagmaBuoyancy},
    {"overlay-melt-fraction", engine::camera::OrbitalDiagnosticOverlayMode::MeltFraction},
    {"overlay-surface-contact-temperature", engine::camera::OrbitalDiagnosticOverlayMode::SurfaceContactTemperature},
    {"overlay-silicate-vapor", engine::camera::OrbitalDiagnosticOverlayMode::SilicateVapor},
    {"overlay-solar-irradiance", engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance},
    {"overlay-solar-energy", engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy},
    {"overlay-cell-area", engine::camera::OrbitalDiagnosticOverlayMode::CellArea},
    {"overlay-specific-internal-energy", engine::camera::OrbitalDiagnosticOverlayMode::SpecificInternalEnergy},
    {"overlay-pressure", engine::camera::OrbitalDiagnosticOverlayMode::Pressure},
    {"overlay-pressure-anomaly", engine::camera::OrbitalDiagnosticOverlayMode::PressureAnomaly},
    {"overlay-flow-speed", engine::camera::OrbitalDiagnosticOverlayMode::FlowSpeed},
    {"overlay-density", engine::camera::OrbitalDiagnosticOverlayMode::Density},
    {"overlay-advected-mass", engine::camera::OrbitalDiagnosticOverlayMode::AdvectedMass},
    {"overlay-cell-volume", engine::camera::OrbitalDiagnosticOverlayMode::CellVolume},
}};

} // namespace derivean::application::ui
