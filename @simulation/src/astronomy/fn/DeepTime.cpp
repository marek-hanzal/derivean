#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

// Before today the distance runs along the record; after it, a constant Q makes a^(13/2) grow
// linearly in time from today's rate.
double moonAxisAt(double before) {
    if (before <= 0) return MoonOrbitAxis * exact::pow(1 + 6.5 * MoonRecessionToday * -before / MoonOrbitAxis, 1 / 6.5);
    const double elatina = ElatinaMoonShare * MoonOrbitAxis;
    if (before <= ElatinaAge) return MoonOrbitAxis + (elatina - MoonOrbitAxis) * before / ElatinaAge;
    return elatina - ProterozoicRecession * (before - ElatinaAge);
}

// Angular momentum of the Moon's orbit about the pair's barycentre.
double orbitMomentum(double axis) {
    const double earth = EarthGM / GravitationalConstant, moon = MoonGM / GravitationalConstant;
    const double reduced = earth * moon / (earth + moon);
    return reduced * std::sqrt((EarthGM + MoonGM) * axis * (1 - MoonEccentricity * MoonEccentricity));
}

// Main-sequence brightening uses Gough (1981) through 9.5 Gyr, then joins
// Schröder & Connon Smith (2008), Table 1 (1 M☉, Z=0.0188, credits/astronomy-geometry.md)
// smoothly across the subgiant and red giant branches up to the RGB tip (12.17 Gyr).
double solarLuminosityAt(double sunAge) {
    const double t = std::max(0.0, sunAge);
    if (t <= 9.5e9)
        return SolarLuminosity / (1.0 + GoughSlope * (1.0 - t / SunAgeToday));

    struct Knot {
        double ageYr;
        double luminositySolar;
    };
    // Knot 0 matches Gough (1981) at 9.50 Gyr (~1.759 L☉) for a continuous join.
    static constexpr std::array<Knot, 8> rgb{{
        {9.50e9, 1.0 / (1.0 + GoughSlope * (1.0 - 9.50e9 / SunAgeToday))},
        {10.00e9, 1.84},
        {10.90e9, 2.73},
        {11.50e9, 5.50},
        {11.90e9, 34.0},
        {12.05e9, 160.0},
        {12.13e9, 850.0},
        {12.17e9, 2730.0},
    }};
    if (t >= rgb.back().ageYr) return SolarLuminosity * rgb.back().luminositySolar;
    const auto hi = std::ranges::upper_bound(rgb, t, {}, &Knot::ageYr);
    const auto& a = *(hi - 1);
    const auto& b = *hi;
    const double u = (t - a.ageYr) / (b.ageYr - a.ageYr);
    return SolarLuminosity * exact::exp(std::lerp(exact::log(a.luminositySolar), exact::log(b.luminositySolar), u));
}

} // namespace

DeepTime deepTimeAt(double age) {
    const double before = PresentAge - age;
    DeepTime state;
    state.moonAxis = moonAxisAt(before);
    const double ratio = state.moonAxis / MoonOrbitAxis;
    state.siderealMonth = SiderealMonth * exact::pow(ratio, 1.5);
    // The Sun drives both precessions at a rate of n☉² / n☾ (Murray & Dermott 1999), so their periods
    // shorten as the Moon recedes.
    state.nodalPeriod = NodalPeriod * exact::pow(ratio, -1.5);
    state.apsidalPeriod = ApsidalPeriod * exact::pow(ratio, -1.5);

    // The Moon's orbit gains what the Earth's spin loses (the spin's moment of inertia from Yoder 1995);
    // the spin cannot fall below the month (lock).
    const double spinToday = 2 * std::numbers::pi / SiderealDay;
    const double total = EarthMomentOfInertia * spinToday + orbitMomentum(MoonOrbitAxis);
    const double spin = std::max((total - orbitMomentum(state.moonAxis)) / EarthMomentOfInertia, 2 * std::numbers::pi / state.siderealMonth);
    state.siderealDay = 2 * std::numbers::pi / spin;

    const double sunAge = std::max(0.0, SunAgeToday - before);
    state.luminosity = solarLuminosityAt(sunAge);
    state.calibrated = before >= 0 && before <= OldestRhythmite;
    return state;
}

double solarDay(double siderealDay) { return siderealDay / (1 - siderealDay / TropicalYear); }

} // namespace derivean::sim
