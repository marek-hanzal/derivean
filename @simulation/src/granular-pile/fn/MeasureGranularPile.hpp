#pragma once

#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-pile/schema/GranularPileReadings.hpp"
#include "granular-pile/schema/GranularPileState.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"

#include <optional>

namespace derivean::simulation::granularPile {

[[nodiscard]] std::optional<GranularPileReadings> measureGranularPile(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    GranularPileState state) noexcept;

} // namespace derivean::simulation::granularPile
