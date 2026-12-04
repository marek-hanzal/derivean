#pragma once

namespace derivean::hydrology {

inline constexpr double BedRoughness = 0.035; // Manning coefficient of a natural bed, s/m^(1/3)

// Macro-grid alluvial valley-fill shielding thickness H* in SPACE (Shobe et al. 2017 §2.2 Eq. 7;
// Blum & Tornqvist 2000 typical continental alluvial-valley fill depth ~100 m on 100-200 km cells,
// credits/landscape.md).
inline constexpr double FluvialCoverShieldingM = 100.0;

// Cell-averaged SPACE effective net settling speed v_s = G * r_ref (Davy & Lague 2009 Table 1
// dimensionless transport-length ratio G ≈ 1.85 at 1 m/yr reference runoff; Shobe et al. 2017
// Eqs. 3 & 11, credits/landscape.md).
inline constexpr double FluvialSettlingMPerYear = 1.85;

// Leopold & Maddock (1953) downstream hydraulic channel width W_c = 4 * sqrt(Q_s) (m / (m³/s)^0.5).
// Shared by regional stream-power routing (RiverSettling.cpp) and subgrid cuts (ChannelCapacity.cpp).
inline constexpr double FluvialChannelWidthCoeff = 4.0;

// Bankfull flood intermittency factor I_f (~1.8 days/yr of active alluvial transport and settling;
// Paola et al. 1992; Parker 2004; Davy & Lague 2009 §4.1, credits/landscape.md).
inline constexpr double BankfullFloodIntermittency = 0.005;

} // namespace derivean::hydrology
