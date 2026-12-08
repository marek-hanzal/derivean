#pragma once

#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-slope/schema/GranularSlopeReadings.hpp"
#include "granular-slope/schema/GranularSlopeState.hpp"

#include <optional>

namespace derivean::simulation::granularSlope {

// Positive slope means the left column is higher.
[[nodiscard]] std::optional<GranularSlopeReadings> measureGranularSlope(
    GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material, GranularSlopeState state) noexcept;

} // namespace derivean::simulation::granularSlope
