#pragma once

#include <array>
#include <cstdint>

namespace derivean::astronomy {

// Standish (1992) JPL "Approximate Positions of the Major Planets" (Table 1, 1800-2050 AD, J2000 ecliptic).
// Elements are held fixed in deep time ("the universe is a constant", docs/handoff/README.md).
// Units: a (AU), e, I (deg), L0 (deg at J2000), dL (deg/Julian century), wBar (deg), node (deg).
struct PlanetElements {
    const char* name;
    double a, e, incDeg, l0Deg, dlDegCy, wBarDeg, nodeDeg;
    double bv; // Johnson B-V colour index
};

inline constexpr std::array<PlanetElements, 7> MajorPlanets{{
    {"Mercury", 0.38709927, 0.20563593,  7.00497902, 252.25032350, 149472.67411175,  77.45779628,  48.33076593, 0.93},
    {"Venus",   0.72333566, 0.00677672,  3.39467605, 181.97909950,  58517.81538729, 131.60246718,  76.67984255, 0.82},
    {"Mars",    1.52371034, 0.09339410,  1.84969142,  -4.55343205,  19140.30268499, -23.94362959,  49.55953891, 1.36},
    {"Jupiter", 5.20288700, 0.04838624,  1.30439695,  34.39644051,   3034.74612775,  14.72847983, 100.47390909, 0.83},
    {"Saturn",  9.53667594, 0.05386179,  2.48599187,  49.95424423,   1222.49362201,  92.59887831, 113.66242448, 1.04},
    {"Uranus", 19.18916464, 0.04725744,  0.77263783, 313.23810451,    428.48202785, 170.95427630,  74.01692503, 0.56},
    {"Neptune",30.06992276, 0.00859048,  1.77004347, -55.12002969,    218.45945325,  44.96476227, 131.78422574, 0.41},
}};

// Known periodic comets with published J2000 ecliptic osculating elements (JPL Small-Body Database).
// Held fixed in deep time. q = perihelion (AU), e = eccentricity, inc/argP/node (deg),
// perihelionJd = reference perihelion Julian Date, periodYr = orbital period (Julian years),
// h0 = absolute visual magnitude, slopeN = heliocentric brightness slope (standard m = H0 + 5 log10(Delta) + 2.5 n log10(r)).
struct CometElements {
    const char* name;
    double q, e, incDeg, argPDeg, nodeDeg;
    double perihelionJd, periodYr;
    double h0, slopeN;
};

inline constexpr std::array<CometElements, 4> PeriodicComets{{
    {"1P/Halley",        0.5860, 0.96714, 162.2627, 111.3325,  58.4201, 2446470.959,  75.32,  5.5, 3.2},
    {"2P/Encke",         0.3360, 0.84826,  11.7800, 186.5400, 334.5700, 2460240.000,   3.30,  9.8, 4.0},
    {"109P/Swift-Tuttle",0.9595, 0.96323, 113.4538, 152.9822, 139.3808, 2448968.824, 133.28,  4.5, 3.6},
    {"17P/Holmes",       2.0532, 0.43256,  19.1126,  24.2590, 326.8646, 2454225.027,   6.88,  9.0, 3.5},
}};

// International Meteor Organization (IMO) annual major meteor shower calendar (Working List of Visual Meteor Showers).
// peakLonDeg: J2000 solar longitude of maximum (deg), fwhmDeg: half-peak width (deg),
// radiantRaDeg / radiantDecDeg: J2000 equatorial radiant (deg), zhr: peak ZHR, speedKmS: v_inf, popIndex: r.
struct MeteorShowerSpec {
    const char* name;
    double peakLonDeg, fwhmDeg;
    double radiantRaDeg, radiantDecDeg;
    double zhr, speedKmS, popIndex;
};

inline constexpr std::array<MeteorShowerSpec, 10> ImoShowers{{
    {"Quadrantids",      283.16, 0.50, 230.0,  49.0, 110.0, 41.0, 2.1},
    {"Lyrids",            32.32, 1.40, 271.0,  34.0,  18.0, 49.0, 2.1},
    {"Eta Aquariids",     45.50, 4.50, 338.0,  -1.0,  50.0, 66.0, 2.4},
    {"S Delta Aquariids",127.00, 6.00, 340.0, -16.0,  25.0, 41.0, 2.5},
    {"Perseids",         140.00, 2.50,  48.0,  58.0, 100.0, 59.0, 2.0},
    {"Draconids",        195.40, 0.60, 262.0,  54.0,  10.0, 20.0, 2.6},
    {"Orionids",         208.00, 3.50,  95.0,  16.0,  20.0, 66.0, 2.5},
    {"Taurids",          230.00, 10.0,  58.0,  22.0,   7.0, 27.0, 2.3},
    {"Leonids",          235.27, 1.20, 152.0,  22.0,  15.0, 71.0, 2.5},
    {"Geminids",         262.20, 1.80, 112.0,  33.0, 150.0, 35.0, 2.6},
}};

} // namespace derivean::astronomy
