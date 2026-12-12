#pragma once

#include "ui/overlay/schema/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 3> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-solar-irradiance", engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance},
    {"overlay-cell-area", engine::camera::OrbitalDiagnosticOverlayMode::CellArea},
}};

} // namespace derivean::application::ui
