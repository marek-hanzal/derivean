#pragma once

namespace derivean::sim {

inline constexpr double FluvialCoverShieldingM = 100.0; // effective coarse-cell alluvial shielding scale (Shobe et al. 2017)
// m/yr, effective net settling (SPACE, Shobe et al. 2017). Allows trunk rivers
// to carry fine sediment ~300-800 km to continental margins rather than dumping
// >95% into the adjacent interior cell.
inline constexpr double FluvialSettlingMPerYear = 1.85;
// Leopold & Maddock (1953) downstream hydraulic channel width W_c = 4 * sqrt(Q_s) (m / (m³/s)^0.5).
// Shared by regional stream-power routing (SphereRivers.cpp) and subgrid cuts (SphereChannelEvolution.cpp).
inline constexpr double FluvialChannelWidthCoeff = 4.0;

} // namespace derivean::sim
