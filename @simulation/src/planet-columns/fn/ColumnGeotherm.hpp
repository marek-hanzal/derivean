#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planetColumns {

// Instantaneous volumetric radiogenic heat production A(t) [W/m^3] of differentiated felsic crust evaluated directly
// from thermodynamics::felsicEquationOfState.radiogenicIsotopes at planetary age elapsedSeconds (Turcotte & Schubert
// 2014 Table 4.2; Lyubetskaya & Korenaga 2007; exact same isotope decay law as column-thermal/fn/RadiogenicHeat.hpp).
[[nodiscard]] inline double computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds) noexcept {
    const auto& felsicEquation = thermodynamics::felsicEquationOfState;
    const double referenceAgeSeconds = felsicEquation.radiogenicReferenceAgeSeconds;
    const double clampedElapsedSeconds =
        std::isfinite(elapsedSeconds) ? std::max(0.0, elapsedSeconds) : referenceAgeSeconds;
    double specificHeatProductionWattsPerKilogram = 0.0;
    for (const auto& isotope : felsicEquation.radiogenicIsotopes) {
        if (!(isotope.presentHeatProductionWattsPerKilogram > 0.0) || !(isotope.halfLifeSeconds > 0.0)) {
            continue;
        }
        const double decayConstantPerSecond = std::numbers::ln2 / isotope.halfLifeSeconds;
        specificHeatProductionWattsPerKilogram +=
            isotope.presentHeatProductionWattsPerKilogram *
            std::exp(-decayConstantPerSecond * (clampedElapsedSeconds - referenceAgeSeconds));
    }
    return referenceFelsicDensityKilogramsPerCubicMeter * specificHeatProductionWattsPerKilogram;
}

// Authoritative 1D steady Dirichlet radiogenic continental crustal geotherm (Jaupart & Mareschal 2003; Turcotte &
// Schubert 2014 Table 4.2; docs/credits.md) with boundary conditions T(0) = T_surface, T(H_lid) = T_mantle,
// time-dependent crustal radiogenic heat production A(t) in [0, H_felsic] from
// felsicEquationOfState.radiogenicIsotopes, and thermal conductivity k =
// felsicEquationOfState.thermalConductivityWattsPerMeterKelvin:
//   T'(0)   = (T_mantle - T_surface) / H_lid + (A(t) * H_felsic / k) * (1 - 0.5 * H_felsic / H_lid)
//   T(H_c)  = min(T_mantle, T_surface + (H_c / H_lid) * (T_mantle - T_surface) +
//                           (A(t) * H_felsic^2 / (2 * k)) * (1 - H_c / H_lid))
// Shared identically by continental brittle/olivine support (ColumnContinentalSupport.cpp), flexural Moho coupling
// (EffectiveElasticThickness.hpp), and Arrhenian lower-crustal spreading (EvaluateLowerCrustSpreadingProperties.cpp).
[[nodiscard]] inline double computeColumnSurfaceGeothermKelvinPerMeter(
    double surfaceTemperatureKelvin, double mantleTemperatureKelvin, double felsicThicknessMeters,
    double thermalLidMeters, double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds) noexcept {
    constexpr double conductivityWattsPerMeterKelvin =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
    const double radiogenicHeatProductionWattsPerCubicMeter =
        computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(elapsedSeconds);
    const double clampedThermalLidMeters = std::max(thermalLidMeters, 1000.0);
    const double mantleContrastKelvin = std::max(0.0, mantleTemperatureKelvin - surfaceTemperatureKelvin);
    const double effectiveFelsicInLidMeters = std::clamp(felsicThicknessMeters, 0.0, clampedThermalLidMeters);
    const double felsicLidFraction = effectiveFelsicInLidMeters / clampedThermalLidMeters;
    return (mantleContrastKelvin / clampedThermalLidMeters) +
           ((radiogenicHeatProductionWattsPerCubicMeter * effectiveFelsicInLidMeters) /
            conductivityWattsPerMeterKelvin) *
               (1.0 - 0.5 * felsicLidFraction);
}

[[nodiscard]] inline double computeColumnMohoTemperatureKelvin(
    double surfaceTemperatureKelvin, double mantleTemperatureKelvin, double felsicThicknessMeters,
    double totalCrustThicknessMeters, double thermalLidMeters,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds) noexcept {
    constexpr double conductivityWattsPerMeterKelvin =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
    const double radiogenicHeatProductionWattsPerCubicMeter =
        computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(elapsedSeconds);
    const double clampedThermalLidMeters = std::max(thermalLidMeters, 1000.0);
    const double clampedFelsicMeters = std::max(0.0, felsicThicknessMeters);
    const double mantleContrastKelvin = std::max(0.0, mantleTemperatureKelvin - surfaceTemperatureKelvin);
    const double mohoFraction = std::clamp(totalCrustThicknessMeters / clampedThermalLidMeters, 0.0, 1.0);
    const double conductiveMohoKelvin = surfaceTemperatureKelvin + mohoFraction * mantleContrastKelvin;
    const double radiogenicHeatingKelvin =
        ((radiogenicHeatProductionWattsPerCubicMeter * clampedFelsicMeters * clampedFelsicMeters) /
         (2.0 * conductivityWattsPerMeterKelvin)) *
        (1.0 - mohoFraction);
    return std::min(mantleTemperatureKelvin, conductiveMohoKelvin + radiogenicHeatingKelvin);
}

} // namespace derivean::simulation::planetColumns
