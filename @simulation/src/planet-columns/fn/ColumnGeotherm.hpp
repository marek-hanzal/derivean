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
// Effective harmonic crustal thermal conductivity k_eff [W/(m*K)] incorporating excess porous/sedimentary thermal
// blanketing relative to dense crystalline basement while preserving exact felsic EOS conductivity on bare crystalline
// crust so closed-form 1D continental Dirichlet geotherm solutions remain exact.
[[nodiscard]] inline double computeStratifiedCrustalConductivityWattsPerMeterKelvin(
    double totalCrustThicknessMeters, double crustalThermalResistanceSquareMeterKelvinPerWatt,
    double basaltThicknessMeters = 0.0, double felsicThicknessMeters = 0.0) noexcept {
    constexpr double fallbackConductivity =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
    constexpr double basaltConductivity = thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin;
    if (!(totalCrustThicknessMeters > 0.0) || !(crustalThermalResistanceSquareMeterKelvinPerWatt > 0.0)) {
        return fallbackConductivity;
    }
    if (basaltThicknessMeters > 0.0 || felsicThicknessMeters > 0.0) {
        const double crystallineReferenceResistance = std::max(0.0, basaltThicknessMeters) / basaltConductivity +
                                                      std::max(0.0, felsicThicknessMeters) / fallbackConductivity;
        const double excessBlanketingResistance =
            std::max(0.0, crustalThermalResistanceSquareMeterKelvinPerWatt - crystallineReferenceResistance);
        const double effectiveResistance =
            (totalCrustThicknessMeters / fallbackConductivity) + excessBlanketingResistance;
        return std::clamp(totalCrustThicknessMeters / std::max(effectiveResistance, 1.0e-6), 0.25,
                          fallbackConductivity);
    }
    return std::clamp(totalCrustThicknessMeters / crustalThermalResistanceSquareMeterKelvinPerWatt, 0.25,
                      thermodynamics::ironEquationOfState.thermalConductivityWattsPerMeterKelvin);
}

[[nodiscard]] inline double computeColumnSurfaceGeothermKelvinPerMeter(
    double surfaceTemperatureKelvin, double mantleTemperatureKelvin, double felsicThicknessMeters,
    double thermalLidMeters, double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double totalCrustThicknessMeters = 0.0, double crustalThermalResistanceSquareMeterKelvinPerWatt = 0.0,
    double basaltThicknessMeters = 0.0) noexcept {
    const double conductivityWattsPerMeterKelvin = computeStratifiedCrustalConductivityWattsPerMeterKelvin(
        totalCrustThicknessMeters, crustalThermalResistanceSquareMeterKelvinPerWatt, basaltThicknessMeters,
        felsicThicknessMeters);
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
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double crustalThermalResistanceSquareMeterKelvinPerWatt = 0.0, double basaltThicknessMeters = 0.0) noexcept {
    const double conductivityWattsPerMeterKelvin = computeStratifiedCrustalConductivityWattsPerMeterKelvin(
        totalCrustThicknessMeters, crustalThermalResistanceSquareMeterKelvinPerWatt, basaltThicknessMeters,
        felsicThicknessMeters);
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
