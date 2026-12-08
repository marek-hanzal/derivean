#pragma once

#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-slope/schema/GranularSlopeState.hpp"

#include <optional>

namespace derivean::simulation::granularSlope {

// Relax one closed, equal-area pair. Only a slope above the start limit relaxes to the stop limit.
[[nodiscard]] std::optional<GranularSlopeState> relaxGranularSlope(
    GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material, GranularSlopeState state) noexcept;

} // namespace derivean::simulation::granularSlope
