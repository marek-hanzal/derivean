#pragma once

#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Layer-major acceleration fields on the reference sphere. A constant
// field has zero wave number, including the unloaded layer.
[[nodiscard]] std::optional<ColumnValues> buoyancyWaveNumbersPerMeter(const world::WorldGrid& grid,
                                                                      std::span<const MantleResponse> responses);

// Integral of unit vertical speed through one layer. Depth increases inward.
[[nodiscard]] double buoyancyDepthMeters(double topDepthMeters, double thicknessMeters, double waveNumberPerMeter);

} // namespace derivean::simulation::planet
