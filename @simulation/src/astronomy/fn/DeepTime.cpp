#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <tuple>

namespace derivean::astronomy {
namespace {

// Evaluate a C¹ Fritsch-Carlson monotone cubic Hermite (PCHIP) spline at t.
template<size_t N>
double evalHermite(const std::array<double, N>& x, const std::array<double, N>& y,
                   const std::array<double, N>& m, double t) {
    if (t <= x.front()) return y.front();
    if (t >= x.back()) return y.back();
    const auto hi = std::ranges::upper_bound(x, t);
    const size_t i = size_t(hi - x.begin() - 1);
    const double h = x[i + 1] - x[i];
    const double u = (t - x[i]) / h;
    const double u2 = u * u;
    const double u3 = u2 * u;
    return (2.0 * u3 - 3.0 * u2 + 1.0) * y[i]
         + (u3 - 2.0 * u2 + u) * h * m[i]
         + (-2.0 * u3 + 3.0 * u2) * y[i + 1]
         + (u3 - u2) * h * m[i + 1];
}

// Integrate da/dt ∝ a^(-11/2) / Q(t) via y = (a/a₀)^(13/2) so dy/dt ∝ 1/Q(t) > 0 everywhere.
// Passes C¹-smoothly from post-Theia InitialMoonAxis (~4 R⊕) at age = 0 through the
// Williams (2000) rhythmite constraints (Weeli Wolli at 2450 Ma, Elatina at 620 Ma) and
// joins today's LLR recession rate (3.82 cm/yr, Dickey et al. 1994) into constant-Q future growth.
double moonAxisAt(double age) {
    constexpr double r0 = 6.5 * MoonRecessionToday / MoonOrbitAxis; // dy/dt at PresentAge (1/yr)
    if (age >= PresentAge) {
        const double y = 1.0 + r0 * (age - PresentAge);
        return MoonOrbitAxis * core::exact::pow(y, 2.0 / 13.0);
    }
    static const auto spline = [] {
        const double aElatina = ElatinaMoonShare * MoonOrbitAxis;
        const double aWeeli = aElatina - ProterozoicRecession * (OldestRhythmite - ElatinaAge);
        std::array<double, 4> x{0.0, PresentAge - OldestRhythmite, PresentAge - ElatinaAge, PresentAge};
        std::array<double, 4> y{
            core::exact::pow(InitialMoonAxis / MoonOrbitAxis, 6.5),
            core::exact::pow(aWeeli / MoonOrbitAxis, 6.5),
            core::exact::pow(aElatina / MoonOrbitAxis, 6.5),
            1.0,
        };
        std::array<double, 3> h{}, d{};
        for (size_t i = 0; i < 3; ++i) {
            h[i] = x[i + 1] - x[i];
            d[i] = (y[i + 1] - y[i]) / h[i];
        }
        std::array<double, 4> m{};
        m[0] = d[0];
        m[3] = r0;
        for (size_t i = 1; i < 3; ++i) {
            const double w1 = 2.0 * h[i] + h[i - 1];
            const double w2 = h[i] + 2.0 * h[i - 1];
            m[i] = (w1 + w2) / (w1 / d[i - 1] + w2 / d[i]);
        }
        if (m[2] + m[3] > 3.0 * d[2]) m[2] = std::max(0.0, 3.0 * d[2] - m[3]);
        return std::tuple{x, y, m};
    }();
    const auto& [x, y, m] = spline;
    const double yVal = std::max(y.front(), evalHermite(x, y, m, std::max(0.0, age)));
    return MoonOrbitAxis * core::exact::pow(yVal, 2.0 / 13.0);
}

// Angular momentum of the Moon's orbit about the pair's barycentre.
double orbitMomentum(double axis) {
    const double earth = EarthGM / GravitationalConstant, moon = MoonGM / GravitationalConstant;
    const double reduced = earth * moon / (earth + moon);
    return reduced * std::sqrt((EarthGM + MoonGM) * axis * (1 - MoonEccentricity * MoonEccentricity));
}

// Main-sequence brightening uses Gough (1981) through 9.5 Gyr, then joins
// Schröder & Connon Smith (2008), Table 1 (1 M☉, Z=0.0188, credits/astronomy-geometry.md)
// with a C¹ Fritsch-Carlson monotone cubic spline in ln(L/L☉) matching the exact Gough
// derivative at 9.50 Gyr (zero slope jump) up to the RGB tip (12.17 Gyr).
double solarLuminosityAt(double sunAge) {
    const double t = std::max(0.0, sunAge);
    if (t <= 9.5e9)
        return SolarLuminosity / (1.0 + GoughSlope * (1.0 - t / SunAgeToday));

    static const auto rgbSpline = [] {
        constexpr double tJoin = 9.50e9;
        const double denom = 1.0 + GoughSlope * (1.0 - tJoin / SunAgeToday);
        const double lJoin = 1.0 / denom;
        // Exact d(ln L)/dt of Gough (1981) at t = 9.50 Gyr for a C¹ join.
        const double dLogLJoin = (GoughSlope / SunAgeToday) / denom;
        std::array<double, 8> x{tJoin, 10.00e9, 10.90e9, 11.50e9, 11.90e9, 12.05e9, 12.13e9, 12.17e9};
        std::array<double, 8> y{
            core::exact::log(lJoin), core::exact::log(1.84), core::exact::log(2.73), core::exact::log(5.50),
            core::exact::log(34.0), core::exact::log(160.0), core::exact::log(850.0), core::exact::log(2730.0),
        };
        std::array<double, 7> h{}, d{};
        for (size_t i = 0; i < 7; ++i) {
            h[i] = x[i + 1] - x[i];
            d[i] = (y[i + 1] - y[i]) / h[i];
        }
        std::array<double, 8> m{};
        m[0] = dLogLJoin;
        for (size_t i = 1; i < 7; ++i) {
            const double w1 = 2.0 * h[i] + h[i - 1];
            const double w2 = h[i] + 2.0 * h[i - 1];
            m[i] = (w1 + w2) / (w1 / d[i - 1] + w2 / d[i]);
        }
        m[7] = d[6];
        // Enforce Fritsch-Carlson monotonicity bounds on each interval.
        for (size_t i = 0; i < 7; ++i) {
            const double alpha = m[i] / d[i];
            const double beta = m[i + 1] / d[i];
            const double sq = alpha * alpha + beta * beta;
            if (sq > 9.0) {
                const double tau = 3.0 / std::sqrt(sq);
                if (i > 0) m[i] *= tau; // preserve exact C¹ join slope m[0] at 9.50 Gyr
                m[i + 1] *= tau;
            }
        }
        return std::tuple{x, y, m};
    }();
    const auto& [x, y, m] = rgbSpline;
    if (t >= x.back()) return SolarLuminosity * core::exact::exp(y.back());
    return SolarLuminosity * core::exact::exp(evalHermite(x, y, m, t));
}

// Reimers RGB solar wind mass loss (Schröder & Connon Smith 2008, Table 1):
// M☉(t)/M☉(0) remains 1.0 on the main sequence and declines smoothly on the RGB to 0.668 M☉
// at the RGB tip (12.17 Gyr), adiabatically expanding Earth's orbit a(t) = a₀ M☉(0)/M☉(t).
double solarMassRatioAt(double sunAge) {
    const double t = std::max(0.0, sunAge);
    if (t <= 11.50e9) return 1.0;
    static const auto massSpline = [] {
        std::array<double, 5> x{11.50e9, 11.90e9, 12.05e9, 12.13e9, 12.17e9};
        std::array<double, 5> y{1.000, 0.992, 0.960, 0.860, 0.668};
        std::array<double, 4> h{}, d{};
        for (size_t i = 0; i < 4; ++i) {
            h[i] = x[i + 1] - x[i];
            d[i] = (y[i + 1] - y[i]) / h[i];
        }
        std::array<double, 5> m{};
        m[0] = 0.0; // exact C¹ flat join with constant 1.0 M☉ main sequence
        for (size_t i = 1; i < 4; ++i) {
            const double w1 = 2.0 * h[i] + h[i - 1];
            const double w2 = h[i] + 2.0 * h[i - 1];
            m[i] = (w1 + w2) / (w1 / d[i - 1] + w2 / d[i]);
        }
        m[4] = d[3];
        for (size_t i = 0; i < 4; ++i) {
            const double alpha = m[i] / d[i];
            const double beta = m[i + 1] / d[i];
            const double sq = alpha * alpha + beta * beta;
            if (sq > 9.0) {
                const double tau = 3.0 / std::sqrt(sq);
                if (i > 0) m[i] *= tau;
                m[i + 1] *= tau;
            }
        }
        return std::tuple{x, y, m};
    }();
    const auto& [x, y, m] = massSpline;
    if (t >= x.back()) return y.back();
    return std::clamp(evalHermite(x, y, m, t), y.back(), 1.0);
}

} // namespace

DeepTime deepTimeAt(double age) {
    const double before = PresentAge - age;
    DeepTime state;
    state.moonAxis = moonAxisAt(age);
    const double ratio = state.moonAxis / MoonOrbitAxis;
    state.siderealMonth = SiderealMonth * core::exact::pow(ratio, 1.5);
    // The Sun drives both precessions at a rate of n☉² / n☾ (Murray & Dermott 1999), so their periods
    // shorten as the Moon recedes.
    state.nodalPeriod = NodalPeriod * core::exact::pow(ratio, -1.5);
    state.apsidalPeriod = ApsidalPeriod * core::exact::pow(ratio, -1.5);

    // The Moon's orbit gains what the Earth's spin loses (the spin's moment of inertia from Yoder 1995);
    // the spin cannot fall below the month (lock).
    const double spinToday = 2 * std::numbers::pi / SiderealDay;
    const double total = EarthMomentOfInertia * spinToday + orbitMomentum(MoonOrbitAxis);
    const double spin = std::max((total - orbitMomentum(state.moonAxis)) / EarthMomentOfInertia, 2 * std::numbers::pi / state.siderealMonth);
    state.siderealDay = 2 * std::numbers::pi / spin;

    state.sunAge = std::max(0.0, SunAgeToday - before);
    state.luminosity = solarLuminosityAt(state.sunAge);
    state.solarMassRatio = solarMassRatioAt(state.sunAge);
    state.earthOrbitAxis = EarthOrbitAxis / state.solarMassRatio;
    state.calibrated = before >= 0 && before <= OldestRhythmite;
    return state;
}

double solarDay(double siderealDay) { return siderealDay / (1 - siderealDay / TropicalYear); }

PlanetaryRotation planetaryRotationAt(double ageYears) {
    const double siderealSec = std::max(14400.0, deepTimeAt(ageYears).siderealDay);
    const double solarSec = std::max(14400.0, solarDay(siderealSec));
    return {siderealSec, solarSec, solarSec / 3600.0, 2.0 * std::numbers::pi / siderealSec};
}

} // namespace derivean::astronomy
