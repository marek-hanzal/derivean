#pragma once

namespace derivean::sim {

inline constexpr double FluvialCoverShieldingM = 25.0; // effective L6 alluvial exposure scale
// m/yr, effective net settling. Retains 0.45 incoming passage at a discharge
// of 10¹¹ m³/yr over the 110 km × 110 km reference footprint.
inline constexpr double FluvialSettlingMPerYear = 6.599237158824558;

} // namespace derivean::sim
