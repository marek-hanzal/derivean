#pragma once

#include "planet/atmosphere/type/CoupledPlanetaryEnergyBudgetInput.hpp"

#include <algorithm>

namespace derivean::simulation::planet {

// Exact relative atmosphere mass closure accounting for external outgassing (#383, #102, #18):
//   (M_atmosphere - M_outgassed - M_initial) / (M_initial + M_outgassed).
inline double computeRelativeAtmosphereMassDrift(
    double totalAtmosphereMassKilograms,
    double initialTotalAtmosphereMassKilograms,
    double totalOutgassedAtmosphereMassKilograms
) noexcept {
    const double massScaleKilograms =
        initialTotalAtmosphereMassKilograms + totalOutgassedAtmosphereMassKilograms;
    if (massScaleKilograms <= 0.0) {
        return 0.0;
    }
    const double massResidualKilograms =
        (totalAtmosphereMassKilograms - totalOutgassedAtmosphereMassKilograms) -
        initialTotalAtmosphereMassKilograms;
    return massResidualKilograms / massScaleKilograms;
}

// Shared planetary energy budget closure used identically by CPU initialization diagnostics
// and GPU readback diagnostics. Preserves the exact bit-identical 5-term formula when
// atmosphereEnabled == false, and closes the full 7-term + outgassing budget when enabled:
//   E_surface + E_mantle + E_atmosphere_lower + E_atmosphere_upper
//   + E_radiated_TOA - E_solar_TOA - E_radiogenic - E_outgassed == E_initial.
inline double computeCoupledPlanetaryEnergyBudgetDrift(
    const CoupledPlanetaryEnergyBudgetInput& input
) noexcept {
    if (!input.atmosphereEnabled) {
        if (input.initialSurfaceThermalEnergyJoules <= 0.0) {
            return 0.0;
        }
        const double surfaceAndRadiationDeltaJoules =
            (input.surfaceThermalEnergyJoules - input.initialSurfaceThermalEnergyJoules) +
            input.totalRadiatedEnergyJoules -
            input.totalAbsorbedSolarEnergyJoules;
        if (input.interiorEnergyCoupled && input.initialMantleThermalEnergyJoules > 0.0) {
            const double coupledResidualJoules =
                surfaceAndRadiationDeltaJoules +
                input.mantleEnergyDeltaJoules -
                input.totalRadiogenicEnergyJoules;
            return coupledResidualJoules /
                   (input.initialSurfaceThermalEnergyJoules + input.initialMantleThermalEnergyJoules);
        }
        return surfaceAndRadiationDeltaJoules / input.initialSurfaceThermalEnergyJoules;
    }

    const double atmosphereEnergyDeltaJoules =
        (input.lowerAtmosphereThermalEnergyJoules - input.initialLowerAtmosphereThermalEnergyJoules) +
        (input.upperAtmosphereThermalEnergyJoules - input.initialUpperAtmosphereThermalEnergyJoules) +
        (input.atmosphereKineticEnergyJoules - input.initialAtmosphereKineticEnergyJoules) +
        (input.atmosphereSurfaceGeopotentialEnergyJoules - input.initialAtmosphereSurfaceGeopotentialEnergyJoules) -
        input.totalOutgassedAtmosphereEnergyJoules -
        input.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules -
        input.totalAtmosphereSurfaceGeopotentialWorkJoules;
    const double surfaceAtmosphereAndRadiationDeltaJoules =
        (input.surfaceThermalEnergyJoules - input.initialSurfaceThermalEnergyJoules) +
        atmosphereEnergyDeltaJoules +
        input.totalRadiatedEnergyJoules -
        input.totalAbsorbedSolarEnergyJoules;
    const double baseEnergyScaleJoules =
        input.initialSurfaceThermalEnergyJoules +
        input.initialLowerAtmosphereThermalEnergyJoules +
        input.initialUpperAtmosphereThermalEnergyJoules +
        input.initialAtmosphereKineticEnergyJoules +
        std::max(input.initialAtmosphereSurfaceGeopotentialEnergyJoules, 0.0) +
        input.totalOutgassedAtmosphereEnergyJoules +
        std::max(input.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules, 0.0);

    if (input.interiorEnergyCoupled && input.initialMantleThermalEnergyJoules > 0.0) {
        const double coupledResidualJoules =
            surfaceAtmosphereAndRadiationDeltaJoules +
            input.mantleEnergyDeltaJoules -
            input.totalRadiogenicEnergyJoules;
        const double totalScaleJoules = baseEnergyScaleJoules + input.initialMantleThermalEnergyJoules;
        return (totalScaleJoules > 0.0) ? (coupledResidualJoules / totalScaleJoules) : 0.0;
    }
    return (baseEnergyScaleJoules > 0.0)
               ? (surfaceAtmosphereAndRadiationDeltaJoules / baseEnergyScaleJoules)
               : 0.0;
}

} // namespace derivean::simulation::planet
