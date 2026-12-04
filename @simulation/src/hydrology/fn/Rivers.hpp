#pragma once

#include "tectonics/type/SurfaceExchange.hpp"
#include "hydrology/type/RiverWater.hpp"

#include <span>

namespace derivean::planet { struct Planet; }

namespace derivean::hydrology {

// Years of fluvial evolution. Zero only refreshes hydrology on the current surface.
// If provided, exchanges accumulate into one entry per cell across positive steps.
void erodeSurface(planet::Planet& planet, double dtYears, std::span<tectonics::SurfaceExchange> exchange = {},
                  RiverFunding* riverFunding = nullptr);

struct SedimentPassage {
    double incoming{}; // fraction of incoming sediment carried through the reach
    double local{};    // fraction of sediment released along the reach that exits
};

SedimentPassage sedimentPassage(double dischargeM3Yr, double bedAreaM2);

} // namespace derivean::hydrology
