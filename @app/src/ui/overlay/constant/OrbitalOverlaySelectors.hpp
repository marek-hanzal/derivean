#pragma once

#include "ui/overlay/schema/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 8> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-magma-temperature", engine::camera::OrbitalDiagnosticOverlayMode::MagmaTemperature},
    {"overlay-magma-buoyancy", engine::camera::OrbitalDiagnosticOverlayMode::MagmaBuoyancy},
    {"overlay-convective-flux", engine::camera::OrbitalDiagnosticOverlayMode::ConvectiveFlux},
    {"overlay-melt-fraction", engine::camera::OrbitalDiagnosticOverlayMode::MeltFraction},
    {"overlay-solar-irradiance", engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance},
    {"overlay-solar-energy", engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy},
    {"overlay-cell-area", engine::camera::OrbitalDiagnosticOverlayMode::CellArea},
}};

} // namespace derivean::application::ui
