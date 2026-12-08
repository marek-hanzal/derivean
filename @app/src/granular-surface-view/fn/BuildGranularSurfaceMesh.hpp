#pragma once

#include "granular-surface-lab/schema/AxialCell.hpp"

#include <RmlUi/Core/Mesh.h>
#include <span>

namespace derivean::application::ui {

[[nodiscard]] Rml::Mesh buildGranularSurfaceMesh(std::span<const simulation::granularSurfaceLab::AxialCell> cells,
    std::span<const double> bedElevationsMeters, std::span<const double> heightsMeters,
    double spacingMeters, double referenceHeightMeters,
    double azimuthRadians, Rml::Vector2f viewportPixels);

} // namespace derivean::application::ui
