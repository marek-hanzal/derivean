#pragma once

#include "ui/overlay/schema/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 11> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-solar-irradiance", engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance},
    {"overlay-solar-energy", engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy},
    {"overlay-cell-area", engine::camera::OrbitalDiagnosticOverlayMode::CellArea},
    {"overlay-cell-volume", engine::camera::OrbitalDiagnosticOverlayMode::CellVolume},
    {"overlay-material", engine::camera::OrbitalDiagnosticOverlayMode::Material},
    {"overlay-density", engine::camera::OrbitalDiagnosticOverlayMode::Density},
    {"overlay-specific-internal-energy", engine::camera::OrbitalDiagnosticOverlayMode::SpecificInternalEnergy},
    {"overlay-energy-deviation", engine::camera::OrbitalDiagnosticOverlayMode::EnergyDeviation},
    {"overlay-gravity", engine::camera::OrbitalDiagnosticOverlayMode::Gravity},
    {"overlay-pressure", engine::camera::OrbitalDiagnosticOverlayMode::Pressure},
}};

} // namespace derivean::application::ui
