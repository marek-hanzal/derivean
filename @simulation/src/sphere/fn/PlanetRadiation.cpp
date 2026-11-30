#include "sphere/fn/PlanetRadiation.hpp"

#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/fn/TemperateRadiation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {
namespace {

constexpr double Bar = 1.0e5;
constexpr double ReferencePressure = 1.013 * Bar;
constexpr double StefanBoltzmann = 5.670374419e-8; // W/(m² K⁴)
constexpr double CarbonRadiationLimit = 64.0; // W/m²
constexpr double MeltModelMinimumKelvin = 500.0;
constexpr double CoolModelBlendTopKelvin = 550.0;

// Carone et al. (2025), Appendix B, Eqs. 38–50 and Fig. 14 (credits/planet.md).
const double WaterOpticalDepthPerBar = Bar * std::sqrt(0.75 * 0.25 / (Gravity * ReferencePressure));
const double CarbonOpticalDepthPerBar = Bar * std::sqrt(0.75 * 0.0008 / (Gravity * ReferencePressure));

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
    const double carbonColumn = pressureBar < 1.0 ? pressureBar * exact::pow(carbonFraction, 0.75)
                                                  : exact::pow(carbonBar, 0.75);
    const double carbonDepth = CarbonOpticalDepthPerBar * carbonColumn;
    const double depth = WaterOpticalDepthPerBar * waterBar + carbonDepth;
    const double emissivity = 2.0 / (depth + 2.0);

    double windowCorrection = 1.0;
    if (pressureBar > 1.0) {
        // Hold the fitted lapse-rate correction at its cold boundary while the
        // thermal source intensity continues to follow the actual temperature.
        const double fitKelvin = std::max(MeltModelMinimumKelvin, kelvin);
        const double carbonWindow = exact::pow(fitKelvin / 1200.0, exact::log10(carbonBar + waterFraction));
        const double waterWindow = exact::pow(fitKelvin / 1500.0, exact::log10(waterBar + carbonFraction));
        windowCorrection = carbonFraction * carbonWindow + waterFraction * waterWindow;
    }
    const double windowFlux = blackbody * emissivity * windowCorrection;

    // The optically thick limit approaches the pure-CO₂ limit at trace H₂O.
    // Weight its emission by the fraction absorbed in the column.
    const double logWater = exact::log10(std::max(1.0e-6, waterFraction));
    const double radiationLimit = std::max(CarbonRadiationLimit,
                                           282.0 + logWater * (66.9 + 4.9 * logWater));
    const double atmosphericFlux = radiationLimit * -exact::expm1(-depth);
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
    if (surfaceKelvin >= CoolModelBlendTopKelvin) return steamLongwave(surfaceKelvin, waterPartialPa, carbonPartialPa);
    const double cool = temperateLongwave(surfaceKelvin, stratosphereKelvin, waterColumnPa, carbonPartialPa);
    if (surfaceKelvin <= MeltModelMinimumKelvin) return cool;
    // Both models cover the overlap. Smooth the change in flux and its
    // temperature derivative at the ends used by the implicit thermal step.
    const double t = (surfaceKelvin - MeltModelMinimumKelvin) / (CoolModelBlendTopKelvin - MeltModelMinimumKelvin);
    return std::lerp(cool, steamLongwave(surfaceKelvin, waterPartialPa, carbonPartialPa), t * t * (3.0 - 2.0 * t));
}

} // namespace derivean::sim
