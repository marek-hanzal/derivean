#pragma once

#include "chronology/constant/Timeline.hpp"

namespace derivean::ocean {

// Running fresh water carries dissolved rock; marine salinity grows towards a mature value with
// the age of the oceans.
inline constexpr double RiverSalinity = 0.12;        // kg/m³
inline constexpr double MatureSalinity = 35.0;       // kg/m³
inline constexpr double SalinityTime = 800 * chronology::Myr;    // e-folding timescale of ocean salinity accumulation

} // namespace derivean::ocean
