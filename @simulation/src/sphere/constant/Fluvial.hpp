#pragma once

namespace derivean::sim {

inline constexpr double FluvialCoverShieldingM = 25.0; // effective L6 alluvial exposure scale
// m/yr, effective net settling (SPACE, Shobe et al. 2017). Allows trunk rivers
// to carry fine sediment ~300-800 km to continental margins rather than dumping
// >95% into the adjacent interior cell.
inline constexpr double FluvialSettlingMPerYear = 1.85;

} // namespace derivean::sim
