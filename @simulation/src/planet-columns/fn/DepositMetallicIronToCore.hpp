#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/BolideConservationLedger.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::planetColumns {

// Computes the exact first-law thermal enthalpy [J] carried by metallic iron segregating from a crustal column into the
// planetary core reservoir (Rubie et al. 2003; Monteux et al. 2009):
//   - Uses metallic iron's exact partial specific enthalpy inside ColumnEnthalpy's linear crustal mixture
//     e_Fe(T_c, phi_c) = c_{p,Fe} * T_c + phi_c * L_Fe so residual silicate crust stays isothermal without artificial
//     c_{p,silicate} <-> c_{p,Fe} temperature spikes.
//   - Smoothly blends toward crustInternalEnergyJoules as transferredIronMass -> totalCrustMass so complete crustal
//     removal never strands thermal energy in a zero-mass crust.
//   - Accounting boundary: gravitational segregation potential energy release Delta E_grav ~ m_Fe * g * (R_p - R_core)
//     is intentionally excluded because VerifyPlanetColumnStep closes internal energy strictly against thermal and
//     bolide kinetic ledgers without a gravitational-potential reservoir.
[[nodiscard]] inline double computeConservativeCrustMetallicIronTransferEnergyJoules(
    double crustTemperatureKelvin, double surfaceLiquidFraction, double totalCrustMassKilograms,
    double crustInternalEnergyJoules, double transferredIronMassKilograms) noexcept {
    if (!(transferredIronMassKilograms > 0.0) || !(crustInternalEnergyJoules > 0.0) ||
        !(totalCrustMassKilograms > 0.0)) {
        return 0.0;
    }
    if (transferredIronMassKilograms >= totalCrustMassKilograms * (1.0 - 1.0e-12)) {
        return crustInternalEnergyJoules;
    }
    const double clampedTemperatureKelvin = std::max(crustTemperatureKelvin, 0.0);
    const double clampedLiquidFraction = std::clamp(surfaceLiquidFraction, 0.0, 1.0);
    const double ironPartialSpecificEnthalpyJoulesPerKilogram =
        coreSpecificHeatCapacityJoulesPerKilogramKelvin * clampedTemperatureKelvin +
        clampedLiquidFraction * thermodynamics::ironEquationOfState.latentHeatOfFusionJoulesPerKilogram;
    return std::clamp(transferredIronMassKilograms * ironPartialSpecificEnthalpyJoulesPerKilogram, 0.0,
                      crustInternalEnergyJoules);
}

// Conservatively deposits segregated metallic iron mass [kg] and its thermal enthalpy [J] into PlanetCoreReservoir
// using 106-bit Neumaier compensation so sub-ULP increments relative to ~1.4e31 J core energy never drift against
// VerifyPlanetColumnStep. Set recordInternalCoreSegregation = true for crustal-to-core transfers (subduction,
// delamination, Rayleigh-Taylor diapirism) and false for direct bolide-impact core accretion already tracked in
// bolideLedger.coreAccretedMassKilograms.
inline void depositMetallicIronIntoCoreReservoir(PlanetColumns& columns, double ironMassKilograms,
                                                 double thermalEnergyJoules,
                                                 bool recordInternalCoreSegregation) noexcept {
    const double clampedMassKilograms = std::max(0.0, ironMassKilograms);
    const double clampedEnergyJoules = std::max(0.0, thermalEnergyJoules);
    if (!(clampedMassKilograms > 0.0) && !(clampedEnergyJoules > 0.0)) {
        return;
    }
    columns.core.massKilograms += clampedMassKilograms;
    accumulateCompensatedScalar(columns.core.internalEnergyJoules, columns.core.internalEnergyCompensationJoules,
                                clampedEnergyJoules);
    const double coreHeatCapacityJoulesPerKelvin =
        columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;
    columns.core.temperatureKelvin =
        (columns.core.internalEnergyJoules + columns.core.internalEnergyCompensationJoules) /
        std::max(coreHeatCapacityJoulesPerKelvin, 1.0);
    if (recordInternalCoreSegregation && clampedMassKilograms > 0.0) {
        accumulateCompensatedScalar(columns.cumulativeSegregatedCoreIronMassKilograms,
                                    columns.cumulativeSegregatedCoreIronMassCompensationKilograms,
                                    clampedMassKilograms);
    }
}

// Re-inverts crustal temperature and liquid fraction after conservative iron mass & enthalpy removal, handing any
// residual energy into the underlying mantle column if total crustal mass becomes identically zero.
inline void refreshColumnCrustThermalStateAfterIronRemoval(PlanetColumns& columns, std::size_t columnIndex) noexcept {
    const double basaltMassKilograms = columns.basaltMassKilograms[columnIndex];
    const double felsicMassKilograms = columns.felsicMassKilograms[columnIndex];
    const double surfaceIronMassKilograms = columns.surfaceIronMassKilograms[columnIndex];
    const double totalCrustMassKilograms = basaltMassKilograms + felsicMassKilograms + surfaceIronMassKilograms;
    if (totalCrustMassKilograms > 0.0) {
        const double felsicFraction = std::clamp(felsicMassKilograms / totalCrustMassKilograms, 0.0, 1.0);
        const double ironFraction = std::clamp(surfaceIronMassKilograms / totalCrustMassKilograms, 0.0, 1.0);
        const double specificEnthalpyJoulesPerKilogram =
            std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] / totalCrustMassKilograms);
        const CrustThermalState inverted =
            invertCrustSpecificEnthalpy(specificEnthalpyJoulesPerKilogram, felsicFraction, ironFraction);
        columns.crustTemperatureKelvin[columnIndex] = std::max(inverted.temperatureKelvin, 1.0);
        columns.surfaceLiquidFraction[columnIndex] = inverted.liquidFraction;
        return;
    }
    if (columns.crustInternalEnergyJoules[columnIndex] > 0.0) {
        columns.mantleInternalEnergyJoules[columnIndex] += columns.crustInternalEnergyJoules[columnIndex];
        columns.crustInternalEnergyJoules[columnIndex] = 0.0;
        const double mantleMassKilograms = columns.mantleMassKilograms[columnIndex];
        if (mantleMassKilograms > 0.0) {
            columns.mantleTemperatureKelvin[columnIndex] = std::max(
                1.0, invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[columnIndex] / mantleMassKilograms)
                         .temperatureKelvin);
        }
    }
    columns.surfaceLiquidFraction[columnIndex] = 0.0;
}

} // namespace derivean::simulation::planetColumns
