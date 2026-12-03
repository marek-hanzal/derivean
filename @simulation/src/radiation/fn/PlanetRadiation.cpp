#include "radiation/fn/PlanetRadiation.hpp"

#include "core/fn/Approx.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/TemperateRadiation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::radiation {
namespace {

constexpr double Bar = 1.0e5;
constexpr double ReferencePressure = 1.013 * Bar;
constexpr double StefanBoltzmann = 5.670374419e-8; // W/(m² K⁴)
constexpr double CarbonRadiationLimit = 64.0; // W/m²
constexpr double MeltModelMinimumKelvin = 500.0;

// Carone et al. (2025), Appendix B, Eqs. 38–50 and Fig. 14 (credits/planet.md).
const double WaterOpticalDepthPerBar = Bar * std::sqrt(0.75 * 0.25 / (physics::Gravity * ReferencePressure));
const double CarbonOpticalDepthPerBar = Bar * std::sqrt(0.75 * 0.0008 / (physics::Gravity * ReferencePressure));

inline double pow075(double x) {
    const double s = std::sqrt(x);
    return s * std::sqrt(s);
}

double steamLongwave(double surfaceKelvin, double waterPartialPa, double carbonPartialPa) {
    const double kelvin = std::max(0.0, surfaceKelvin);
    const double kelvinSquared = kelvin * kelvin;
    const double blackbody = StefanBoltzmann * kelvinSquared * kelvinSquared;
    const double waterBar = std::max(0.0, waterPartialPa) / Bar;
    const double carbonBar = std::max(0.0, carbonPartialPa) / Bar;
    const double pressureBar = waterBar + carbonBar;
    if (pressureBar == 0.0) return blackbody;

    const double waterFraction = waterBar / pressureBar;
    const double carbonFraction = carbonBar / pressureBar;

    // Continue the depth linearly with column mass below the fit's one-bar boundary.
    const double carbonColumn = pressureBar < 1.0 ? pressureBar * pow075(carbonFraction)
                                                  : pow075(carbonBar);
    const double carbonDepth = CarbonOpticalDepthPerBar * carbonColumn;
    const double depth = WaterOpticalDepthPerBar * waterBar + carbonDepth;
    const double emissivity = 2.0 / (depth + 2.0);

    double windowCorrection = 1.0;
    if (pressureBar > 1.0) {
        // Hold the fitted lapse-rate correction at its cold boundary while the
        // thermal source intensity continues to follow the actual temperature.
        // Clamp exponent >= -3.5 so T^4 * windowCorrection remains strictly increasing in T.
        const double fitKelvin = std::max(MeltModelMinimumKelvin, kelvin);
        const double carbonExp = std::max(-3.5, core::approx::log10(std::max(1.0e-6, carbonBar + waterFraction)));
        const double waterExp = std::max(-3.5, core::approx::log10(std::max(1.0e-6, waterBar + carbonFraction)));
        const double carbonWindow = core::approx::pow(fitKelvin / 1200.0, carbonExp);
        const double waterWindow = core::approx::pow(fitKelvin / 1500.0, waterExp);
        windowCorrection = carbonFraction * carbonWindow + waterFraction * waterWindow;
    }
    const double windowFlux = blackbody * emissivity * windowCorrection;

    // The optically thick limit approaches the pure-CO₂ limit at trace H₂O.
    // Weight its emission by the fraction absorbed in the column.
    const double logWater = core::approx::log10(std::max(1.0e-6, waterFraction));
    const double radiationLimit = std::max(CarbonRadiationLimit,
                                           282.0 + logWater * (66.9 + 4.9 * logWater));
    const double atmosphericFlux = radiationLimit * -core::approx::expm1(-depth);
    return std::min(blackbody, std::max(windowFlux, atmosphericFlux));
}

} // namespace

double radiativeSkinKelvin(double absorbedShortwave) {
    // One upward and one downward thermal stream from the optically thin
    // stratosphere share the energy input (Gilbert-Janizek et al. 2026, credits/planet.md).
    return std::sqrt(std::sqrt(absorbedShortwave / (2.0 * StefanBoltzmann)));
}

double planetLongwave(double surfaceKelvin, double waterPartialPa, double carbonPartialPa,
                      double waterColumnPa, double stratosphereKelvin) {
    (void)waterPartialPa;
    if (surfaceKelvin <= MeltModelMinimumKelvin)
        return temperateLongwave(surfaceKelvin, stratosphereKelvin, waterColumnPa, carbonPartialPa);

    // Anchor Carone et al. (2025) high-temperature magma-ocean emission continuously and
    // monotonically to the correlated-k KT21 table at 500 K using the total H₂O column
    // (eliminating the -142 W/m² dry-CO₂ drop, the +1129 W/m² missing-N₂ cliff at 400 ppm,
    // and any discontinuity at the 647 K water critical point).
    const double f0 = temperateLongwave(MeltModelMinimumKelvin, stratosphereKelvin, waterColumnPa, carbonPartialPa);
    const double sT = steamLongwave(surfaceKelvin, waterColumnPa, carbonPartialPa);
    const double s0 = steamLongwave(MeltModelMinimumKelvin, waterColumnPa, carbonPartialPa);
    double flux;
    if (s0 > f0 && s0 > 0.0) {
        // Account for 1 bar N₂ broadening present in KT21 at 500 K; factor = (f0/s0)^(500/T)
        // matches KT21 exactly at 500 K and relaxes monotonically toward 1 as Planck emission
        // shifts into short-IR transparent windows at magma-ocean temperatures.
        flux = sT * core::approx::pow(f0 / s0, MeltModelMinimumKelvin / surfaceKelvin);
    } else {
        // When Carone's optically thick 64 W/m² floor lies below KT21 at 500 K (e.g. dry 40 bar CO₂),
        // continue smoothly upward from f0 until Carone's thermal window flux overtakes it.
        flux = std::max(sT, f0 * (1.0 + 2.0e-4 * (surfaceKelvin - MeltModelMinimumKelvin)));
    }
    const double maxT = std::max(surfaceKelvin, stratosphereKelvin);
    const double maxT2 = maxT * maxT;
    const double blackbody = StefanBoltzmann * maxT2 * maxT2;
    return std::min(blackbody, std::max(flux, f0 * (1.0 + 1.0e-4 * (surfaceKelvin - MeltModelMinimumKelvin))));
}

} // namespace derivean::radiation
