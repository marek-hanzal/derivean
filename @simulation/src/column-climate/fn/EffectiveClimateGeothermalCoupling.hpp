#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/schema/ColumnCrustBulkProperties.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnClimate::detail {

struct EffectiveClimateGeothermalCoupling {
    double conductanceWattsPerSquareMeterKelvin = 0.0;
    double interiorTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;
};

// Exact Backward-Euler two-node elimination of crustal heat capacity C_c/(A*dt) and sub-Moho lithospheric mantle
// conductance G_mc in series with upper-crust conductance G_s (matching EvaluateMagmaOceanHeatTransfer.cpp):
//   q_geo = G_eff * (T_eff - T_s),
//   G_eff = G_s * (G_cap + G_mc) / (G_s + G_cap + G_mc),
//   T_eff = (G_cap * T_c + G_mc * T_m) / (G_cap + G_mc).
// Eliminates the thin-crust H_c -> 0 geothermal singularity (where bare k_c/(0.5*H_c) reached 0.5 W/(m^2*K) and
// exported > 300 W/m^2 for 0.5 Myr out of excavated craters or subducted trenches) while collapsing identically to
// steady-state Fourier lithospheric conduction (1 / (R_s + R_mc), T_m) as dt -> +infinity and instantaneous G_s, T_c
// as dt -> 0+. Passing thermalSubstepDurationSeconds <= 0.0 (or non-finite, including the default 0.0) acts as the
// explicit sentinel selecting the steady-state dt -> +infinity Fourier limit (crustTransientConductance = 0.0).
[[nodiscard]] inline EffectiveClimateGeothermalCoupling evaluateEffectiveClimateGeothermalCoupling(
    const planetColumns::ColumnCrustBulkProperties& bulk, double cellAreaSquareMeters, double thermalLidMeters,
    double crustConductivityWattsPerMeterKelvin, double crustTemperatureKelvin, double mantleTemperatureKelvin,
    double thermalSubstepDurationSeconds) noexcept {
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    const double crustThicknessMeters = std::max(1.0, bulk.totalThicknessMeters);
    const double clampedLidMeters = std::max(1.0, thermalLidMeters);
    const double crustHalfDepthMeters = std::max(1.0, 0.5 * std::min(crustThicknessMeters, clampedLidMeters));
    const double lowerCrustLidDepthMeters =
        std::max(0.0, std::min(crustThicknessMeters, clampedLidMeters) - crustHalfDepthMeters);
    const double subCrustMantleLidDepthMeters = std::max(0.0, clampedLidMeters - crustThicknessMeters);
    const double clampedConductivity = std::max(crustConductivityWattsPerMeterKelvin, 1.0e-3);
    const double solidSurfaceResistance = crustHalfDepthMeters / clampedConductivity;
    const double solidMantleCrustResistance =
        std::max(solidSurfaceResistance,
                 (lowerCrustLidDepthMeters / clampedConductivity) +
                     (subCrustMantleLidDepthMeters / planetColumns::mantleThermalConductivityWattsPerMeterKelvin));
    const double solidSurfaceConductance = 1.0 / solidSurfaceResistance;
    const double solidMantleCrustConductance = 1.0 / solidMantleCrustResistance;

    double crustTransientConductance = 0.0;
    if (thermalSubstepDurationSeconds > 0.0 && std::isfinite(thermalSubstepDurationSeconds) &&
        bulk.totalMassKilograms > 0.0 && cellAreaSquareMeters > 0.0) {
        const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);
        const double crustHeatCapacityPerArea =
            (bulk.totalMassKilograms / cellAreaSquareMeters) * phase.specificHeatJoulesPerKilogramKelvin;
        crustTransientConductance = crustHeatCapacityPerArea / thermalSubstepDurationSeconds;
    }

    const double interiorSupportConductance = crustTransientConductance + solidMantleCrustConductance;
    const double seriesConductance = (solidSurfaceConductance * interiorSupportConductance) /
                                     std::max(solidSurfaceConductance + interiorSupportConductance, 1.0e-30);
    const double clampedCrustTemperature = std::max(crustTemperatureKelvin, cosmicBackground);
    const double clampedMantleTemperature = std::max(mantleTemperatureKelvin, cosmicBackground);
    const double effectiveInteriorTemperature = interiorSupportConductance > 0.0
                                                    ? ((crustTransientConductance * clampedCrustTemperature +
                                                        solidMantleCrustConductance * clampedMantleTemperature) /
                                                       interiorSupportConductance)
                                                    : clampedMantleTemperature;
    return EffectiveClimateGeothermalCoupling{
        .conductanceWattsPerSquareMeterKelvin =
            std::min(seriesConductance, climateBalanceMaximumGeothermalConductanceWattsPerSquareMeterKelvin),
        .interiorTemperatureKelvin = std::max(effectiveInteriorTemperature, cosmicBackground),
    };
}

} // namespace derivean::simulation::columnClimate::detail
