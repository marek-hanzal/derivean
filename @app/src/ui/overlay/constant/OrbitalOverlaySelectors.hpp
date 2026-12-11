#pragma once

#include "ui/overlay/schema/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

inline constexpr std::array<OrbitalOverlaySelector, 2> orbitalOverlaySelectors = {{
    {"overlay-natural-surface", engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface},
    {"overlay-cell-area", engine::camera::OrbitalDiagnosticOverlayMode::CellArea},
}};

} // namespace derivean::application::ui
