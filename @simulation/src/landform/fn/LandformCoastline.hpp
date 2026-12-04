#pragma once

#include "landform/fn/LandformFlow.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::grid { struct DetailGrid; }

namespace derivean::landform {

// Exact sub-cell volumetric marine water integral V_water(H) = sum_v A_v * max(0, H - (z_0(v) + r(v))).
double volumetricMarineWaterM3(const grid::DetailGrid& detail,
                               std::span<const int32_t> vertices,
                               std::span<const LandformColumn> columns,
                               std::span<const LandformLayers> relief,
                               double seaLevel);

// Verifies that every locally submerged vertex in `vertices` (z < seaLevel) connects through
// submerged fine neighbors to a pre-existing marine-wet vertex (zero isolated inland saltwater pits).
// Passing `coarseOceanWet` ensures identical cross-cell ocean seeds for both global and local `columns`.
bool marineSubmergedConnected(const grid::DetailGrid& detail,
                              std::span<const int32_t> vertices,
                              std::span<const LandformColumn> columns,
                              std::span<const LandformLayers> relief,
                              double seaLevel,
                              std::span<const uint8_t> coarseOceanWet = {});

// Projects coastal relief on `owner` onto volumetric marine water equilibrium V_water(H) = V_alloc
// while strictly conserving per-layer rock volume (sum A_v r_l(v) = targetNetBulkM3[l]), layer
// thickness positivity, and marine connectivity — enabling fjords, estuaries, headlands, and deltas
// at fixed sea level H without borrowing unbudgeted ocean water.
void projectCoastalVolumetricEquilibrium(const grid::DetailGrid& detail,
                                         int owner,
                                         double seaLevel,
                                         std::span<const LandformColumn> columns,
                                         std::span<LandformLayers> relief,
                                         const std::array<double, 4>& targetNetBulkM3 = {},
                                         std::span<const uint8_t> coarseOceanWet = {});

} // namespace derivean::landform
