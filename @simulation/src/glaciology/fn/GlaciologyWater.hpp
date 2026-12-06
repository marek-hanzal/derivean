#pragma once

#include "glaciology/fn/StepGlaciology.hpp"

#include <cstdint>
#include <span>

namespace derivean::core { class Workers; }

namespace derivean::glaciology {

enum class WetKind : uint8_t { Dry = 0, Marine = 1, Freshwater = 2 };

// Returns the initial standing freshwater volume (m^3) excluded from marine drawdown.
double initialFreshwaterVolumeM3(const GlaciologyContext& ctx);

// Classifies each cell as Dry, Marine (ocean or isolated salt pool), or Freshwater (inland lake)
// and computes each wet cell's actual standing water surface head (m) for SIA calving gradients.
void classifySubmergedCells(const GlaciologyContext& ctx, bool hasOcean,
                            std::span<uint8_t> submergedMask, std::span<uint8_t> wetKind,
                            std::span<double> waterSurfaceM, core::Workers* workers);

// Routes per-cell calving fluxes directly to their receiving basin (inland freshwater lake vs
// marine ocean), applies remaining surface-MB / basal-melt ocean exchange, and balances
// ocean.surfaceWater identically against deltaIceWaterM3.
void applyGlaciologyWaterTransfers(GlaciologyContext& ctx, std::span<const uint8_t> wetKind,
                                   std::span<const double> calvedIceM3,
                                   std::span<const double> waterSurfaceM,
                                   double deltaIceWaterM3, bool hasNonCalvingOceanExchange);

} // namespace derivean::glaciology
