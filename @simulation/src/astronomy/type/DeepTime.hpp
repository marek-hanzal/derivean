#pragma once

namespace derivean::astronomy {

// The slow state of the sky at one planet age: the Moon's distance, the day and month it sets, and
// the Sun's brightness. Every value is today's at `PresentAge`.
//
// Range and accuracy (see docs/handoff/astronomy.md):
//   - 0 to 2450 Ma before today (`calibrated`): the Moon's distance meets the rhythmite record
//     (Williams 2000) by construction; the day follows from conserving the angular momentum of the
//     Earth–Moon pair and comes out 22.1 h at 620 Ma against 21.9 ± 0.4 h measured (solar tides, which
//     also brake the spin, are left out); the Sun (Gough 1981) is good to a few per cent.
//   - Older than 2450 Ma and after today: extrapolations of the same laws, with no record to meet. The
//     world's ages end at 12 Gyr; the spin would meet the month (lock) only near 20 Gyr.
//   - Held at today's for short-term J2000 ephemeris: the axis's precession rate (it depends on the
//     spin and the Moon). Long-term orbital cycles (eccentricity ~100/405 kyr, obliquity ~41 kyr,
//     climatic precession ~19/23 kyr; Berger 1978; Laskar et al. 2004) are provided by MilankovitchState.
struct MilankovitchState {
    double eccentricity{0.016708634}; // orbital eccentricity e in [0, ~0.068]
    double obliquityRad{0.4090928};   // axial tilt epsilon (rad, ~22.1°..24.5° around 23.32°)
    double precessionPhaseRad{};      // climatic precession longitude varpi from moving vernal equinox (rad)
    double insolation65NAnomalyWm2{}; // W/m², 65°N summer-solstice daily insolation anomaly vs modern baseline
    double orbitalForcingFactor{1.0}; // exact Keplerian global annual-mean TOA factor (1 - e^2)^(-1/2) (Berger 1978)
    bool operator==(const MilankovitchState&) const = default;
};

struct DeepTime {
    double moonAxis{};          // m, semi-major axis of the Moon's orbit
    double siderealMonth{};     // s
    double nodalPeriod{};       // s, regression of the Moon's node against the equinox
    double apsidalPeriod{};     // s, advance of the Moon's perigee against the equinox
    double siderealDay{};       // s, one turn of the Earth against the equinox
    double luminosity{};        // W
    double solarMassRatio{1.0}; // M☉(t) / M☉(0), declining on the RGB (Schröder & Connon Smith 2008)
    double earthOrbitAxis{};    // m, adiabatically expanding Earth semi-major axis a(t) = a₀ / solarMassRatio
    double sunAge{};            // yr, solar age from ZAMS (strictly > 0 at Earth post-Theia Year 0)
    bool calibrated{};          // inside the range the record constrains
};

} // namespace derivean::astronomy
