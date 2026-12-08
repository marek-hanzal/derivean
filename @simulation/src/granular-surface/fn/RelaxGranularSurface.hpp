#pragma once

#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "granular-surface/schema/GranularSurfaceFace.hpp"
#include "granular-surface/schema/GranularSurfaceState.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::granularSurface {

// One simultaneous relaxation step on a flat bed with equal footprints and face distances.
// The topology supplies each shared face once and remains fixed for the lifetime of the state.
[[nodiscard]] std::optional<GranularSurfaceState> relaxGranularSurface(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    std::span<const GranularSurfaceFace> faces, const GranularSurfaceState& state);

} // namespace derivean::simulation::granularSurface
