#pragma once

#include "hydrology/type/HydrologyContext.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <span>

namespace derivean::hydrology {

// Years of fluvial evolution. Zero only refreshes hydrology on the current surface.
// If provided, exchanges accumulate into one entry per cell across positive steps.
void erodeSurface(HydrologyContext& ctx, double dtYears, std::span<tectonics::SurfaceExchange> exchange = {},
                  RiverFunding* riverFunding = nullptr);

struct SedimentPassage {
    double incoming{}; // fraction of incoming sediment carried through the reach
    double local{};    // fraction of sediment released along the reach that exits
};

SedimentPassage sedimentPassage(double dischargeM3Yr, double bedAreaM2);

} // namespace derivean::hydrology
