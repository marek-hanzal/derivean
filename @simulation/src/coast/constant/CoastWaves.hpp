#pragma once

#include "chronology/type/Calendar.hpp"

namespace derivean::coast {

// Baseline background swell wind floor in m/s when local wind is calm.
inline constexpr float StormCalm = 2.0f;       // m/s

// Fetch-limited growth in deep water (Sverdrup–Munk–Bretschneider): g·H/U² = 0.0016·(g·F/U²)^½,
// so H² grows by FetchGrowth·U² for every metre of open water, up to the fully developed sea
// H = FullSea·U².
inline constexpr float FetchGrowth = 2.61e-7f;
inline constexpr float FullSea = 0.0248f;
inline constexpr float Breaker = 0.5f;         // significant height a depth of one metre lets pass
// A wave loses height over a rough shallow bed as dH/dx = −BedFriction·H²/h² (friction factor 0.1):
// it is what lets a shore platform or a shoal shelter what lies behind it.
inline constexpr float BedFriction = 0.0106f;

// Half the spring-tide waterline excursion on an open marine coast.
inline constexpr float SeaSwing = float(chronology::SpringTide);

// Rock withstands waves lower than Hc = Withstand·(compressive strength in MPa, as jointed and
// crushed at the cell): the force of a breaking wave, ρgH, against the strength it must overcome
// (Sunamura 1977), so the threshold is linear in the strength: ρgHc/strength ≈ 2e-4. Above it each
// train of height H cuts the foot back by Quarry·(H − Hc)/Hc² metres a year.
inline constexpr float Withstand = 0.02f;
inline constexpr float Quarry = 0.02f;
inline constexpr float LeastWithstand = 0.03f;   // m, threshold for loose or crushed material
inline constexpr float CrushedStrength = 0.15f;  // share of its strength rock keeps where a cell is all joint corridor

} // namespace derivean::coast
