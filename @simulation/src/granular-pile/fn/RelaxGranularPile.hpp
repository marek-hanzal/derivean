#pragma once

#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-pile/schema/GranularPileState.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"

#include <optional>

namespace derivean::simulation::granularPile {

// One simultaneous avalanche across the initially unstable faces of three equal cells.
[[nodiscard]] std::optional<GranularPileState> relaxGranularPile(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    GranularPileState state) noexcept;

} // namespace derivean::simulation::granularPile
