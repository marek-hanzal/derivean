#pragma once

#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "granular-surface/schema/GranularSurfaceFace.hpp"
#include "granular-surface/schema/GranularSurfaceState.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::granularSurface {

// One simultaneous relaxation step with equal footprints and horizontal face distances.
// An empty bed profile represents a flat bed at the zero elevation datum.
// The topology supplies each shared face once and remains fixed for the lifetime of the state.
[[nodiscard]] std::optional<GranularSurfaceState> relaxGranularSurface(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    std::span<const GranularSurfaceFace> faces, const GranularSurfaceState& state,
    std::span<const double> bedElevationsMeters = {});

} // namespace derivean::simulation::granularSurface
