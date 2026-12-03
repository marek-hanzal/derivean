#pragma once

namespace derivean::astronomy {

// The planet's post-Theia age at which the sky is today's: Earth's Moon-forming impact occurred
// ~70 Myr after solar ZAMS (SunAgeToday = 4.57 Gyr, CAI/solar formation; Kleine et al. 2009;
// Barboni et al. 2017; Connelly et al. 2012), so the Sun strictly predates Earth's Year 0.
inline constexpr double PresentAge = 4.50e9;                 // yr since the post-Theia hot initial body

// Post-Theia initial lunar semi-major axis just outside the fluid Roche limit (~4.0 R⊕;
// Touma & Wisdom 1994; Canup & Asphaug 2001).
inline constexpr double InitialMoonAxis = 4.0 * 6371000.0;   // m (~4.0 R⊕)

// The Moon's distance integrates da/dt ∝ a^(-11/2) / Q(t) smoothly (C¹ in y = (a/a₀)^(13/2))
// from InitialMoonAxis at Year 0 through the Williams (2000) tidal rhythmites (Weeli Wolli at
// 2450 Ma, Elatina a/a₀ = 0.965 at 620 Ma) and today's LLR recession of 3.82 cm/yr
// (Dickey et al. 1994; Farhat et al. 2022) into future constant-Q recession (Murray & Dermott 1999).
inline constexpr double ElatinaAge = 620e6;                 // yr before today
inline constexpr double ElatinaMoonShare = 0.965;           // a/a₀
inline constexpr double ProterozoicRecession = 0.0124;      // m/yr
inline constexpr double OldestRhythmite = 2450e6;           // yr before today
inline constexpr double MoonRecessionToday = 0.0382;        // m/yr

// The Sun brightens on the main sequence (Gough 1981, Solar Phys. 74:21): L = L☉ / (1 + 0.4 (1 − t/t☉)),
// joining smoothly (C¹) onto Schröder & Connon Smith (2008) Table 1 through the RGB tip (12.17 Gyr).
inline constexpr double SunAgeToday = 4.57e9;               // yr, t☉
inline constexpr double GoughSlope = 0.4;

} // namespace derivean::astronomy
