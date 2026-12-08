#pragma once

#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "granular-surface/schema/GranularSurfaceReadings.hpp"
#include "granular-surface/schema/GranularSurfaceState.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::granularSurface {

[[nodiscard]] std::optional<GranularSurfaceReadings> measureGranularSurface(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    const GranularSurfaceState& state, std::span<const double> bedElevationsMeters = {}) noexcept;

} // namespace derivean::simulation::granularSurface
