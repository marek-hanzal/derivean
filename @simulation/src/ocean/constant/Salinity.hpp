#pragma once

#include "chronology/constant/Timeline.hpp"

namespace derivean::sim {

// Running fresh water carries dissolved rock; marine salinity grows towards a mature value with
// the age of the oceans.
inline constexpr double RiverSalinity = 0.12;        // kg/m³
inline constexpr double MatureSalinity = 35.0;       // kg/m³
inline constexpr double SalinityTime = 800 * Myr;    // e-folding timescale of ocean salinity accumulation

} // namespace derivean::sim
