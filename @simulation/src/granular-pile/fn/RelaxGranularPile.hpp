#pragma once

#include "granular-material/schema/GranularMaterial.hpp"
#include "granular-pile/schema/GranularPileState.hpp"
#include "granular-slope/schema/GranularSlopeGeometry.hpp"

#include <optional>

namespace derivean::simulation::granularPile {

// One simultaneous outward avalanche from the center to the initially unstable faces.
[[nodiscard]] std::optional<GranularPileState> relaxGranularPile(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    GranularPileState state) noexcept;

} // namespace derivean::simulation::granularPile
