#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>

namespace derivean::simulation::planetColumns {

// Authoritative 1D steady Dirichlet radiogenic continental crustal geotherm (Rudnick & Gao 2003 Table 13; Jaupart &
// Mareschal 2003; docs/credits.md) with boundary conditions T(0) = T_surface, T(H_lid) = T_mantle, uniform crustal
// radiogenic heat production A = continentalRadiogenicHeatProductionWattsPerCubicMeter in [0, H_felsic], and thermal
// conductivity k = felsicEquationOfState.thermalConductivityWattsPerMeterKelvin:
//   T'(0)   = (T_mantle - T_surface) / H_lid + (A * H_felsic / k) * (1 - 0.5 * H_felsic / H_lid)
//   T(H_c)  = min(T_mantle, T_surface + (H_c / H_lid) * (T_mantle - T_surface) +
//                           (A * H_felsic^2 / (2 * k)) * (1 - H_c / H_lid))
// Shared identically by continental brittle/olivine support (ColumnIsostasy.hpp), flexural Moho coupling
// (EffectiveElasticThickness.hpp), and Arrhenian lower-crustal spreading (SpreadLowerCrust.hpp).
[[nodiscard]] inline double computeColumnSurfaceGeothermKelvinPerMeter(double surfaceTemperatureKelvin,
                                                                       double mantleTemperatureKelvin,
                                                                       double felsicThicknessMeters,
                                                                       double thermalLidMeters) noexcept {
    constexpr double conductivityWattsPerMeterKelvin =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
    const double clampedThermalLidMeters = std::max(thermalLidMeters, 1000.0);
    const double mantleContrastKelvin = std::max(0.0, mantleTemperatureKelvin - surfaceTemperatureKelvin);
    const double effectiveFelsicInLidMeters = std::clamp(felsicThicknessMeters, 0.0, clampedThermalLidMeters);
    const double felsicLidFraction = effectiveFelsicInLidMeters / clampedThermalLidMeters;
    return (mantleContrastKelvin / clampedThermalLidMeters) +
           ((continentalRadiogenicHeatProductionWattsPerCubicMeter * effectiveFelsicInLidMeters) /
            conductivityWattsPerMeterKelvin) *
               (1.0 - 0.5 * felsicLidFraction);
}

[[nodiscard]] inline double computeColumnMohoTemperatureKelvin(double surfaceTemperatureKelvin,
                                                               double mantleTemperatureKelvin,
                                                               double felsicThicknessMeters,
                                                               double totalCrustThicknessMeters,
                                                               double thermalLidMeters) noexcept {
    constexpr double conductivityWattsPerMeterKelvin =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
    const double clampedThermalLidMeters = std::max(thermalLidMeters, 1000.0);
    const double clampedFelsicMeters = std::max(0.0, felsicThicknessMeters);
    const double mantleContrastKelvin = std::max(0.0, mantleTemperatureKelvin - surfaceTemperatureKelvin);
    const double mohoFraction = std::clamp(totalCrustThicknessMeters / clampedThermalLidMeters, 0.0, 1.0);
    const double conductiveMohoKelvin = surfaceTemperatureKelvin + mohoFraction * mantleContrastKelvin;
    const double radiogenicHeatingKelvin =
        ((continentalRadiogenicHeatProductionWattsPerCubicMeter * clampedFelsicMeters * clampedFelsicMeters) /
         (2.0 * conductivityWattsPerMeterKelvin)) *
        (1.0 - mohoFraction);
    return std::min(mantleTemperatureKelvin, conductiveMohoKelvin + radiogenicHeatingKelvin);
}

} // namespace derivean::simulation::planetColumns
