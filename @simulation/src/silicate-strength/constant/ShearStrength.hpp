#pragma once

namespace derivean::simulation::planet::silicate {

inline constexpr double maximumPressurePascals = 140.e9;

// Schultz (1994), Table 1, docs/credits.md. Midpoint for a jointed basalt mass.
inline constexpr double cohesionPascals = (1.e6 + 4.e6) / 2.;

// Foley & Becker (2009), section 2.1, equation 6. Approximate their 150 km
// gradient scale by the reference planet's overburden there (6.435 GPa).
// The cap is a game choice in their constant-yield range, not a measured limit.
inline constexpr double ductileLimitPascals = 100.e6;
inline constexpr double pressureSlope = ductileLimitPascals / 6.5e9;

} // namespace derivean::simulation::planet::silicate
