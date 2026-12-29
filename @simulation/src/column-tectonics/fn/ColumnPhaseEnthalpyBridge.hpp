#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "atmosphere-state/fn/OxidizeOrBuryDestroyedVegetationCarbon.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnTectonics::detail {

// Exact first-law mantle-to-crust melt transfer enthalpy [J] accounting for Katz, Spiegelman & Langmuir (2003)
// silicate mantle melting latent heat (Delta H_melt = 4.0e5 J/kg on the solid mantle fraction 1 - phi_m) and the
// c_{p,mantle} <-> c_{p,crust} heat-capacity bridge:
//   - Draws unpaid latent heat from the residual mantle (strictly cooling residual mantle when solid mantle melts).
//   - Caps specific melt enthalpy at crustSpecificEnthalpy(T_mantle, productFelsicFraction) so melt never arrives
//   hotter
//     than its parent mantle (Second Law) and avoids any artificial c_p crustal temperature spike.
//   - Caller adds +energy to crustInternalEnergyJoules and -energy to mantleInternalEnergyJoules (exact 0 drift).
[[nodiscard]] inline double computeConservativeMantleToCrustMeltEnergyJoules(
    double mantleTemperatureKelvin, double mantleSpecificEnergyJoulesPerKilogram, double mantleInternalEnergyJoules,
    double transferredMeltMassKilograms, double productFelsicMassFraction) noexcept {
    if (!(transferredMeltMassKilograms > 0.0) || !(mantleInternalEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double mantleLiquidFraction = planetColumns::mantleLiquidFractionFromTemperature(mantleTemperatureKelvin);
    const double unpaidLatentHeatJoulesPerKilogram =
        (1.0 - mantleLiquidFraction) * silicateMantleMeltingLatentHeatJoulesPerKilogram;
    const double rawMeltSpecificEnthalpy = mantleSpecificEnergyJoulesPerKilogram + unpaidLatentHeatJoulesPerKilogram;
    const double isothermalCrustCeilingSpecificEnthalpy =
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin, productFelsicMassFraction, 0.0);
    const double bridgedMeltSpecificEnthalpy =
        std::max(mantleSpecificEnergyJoulesPerKilogram,
                 std::min(rawMeltSpecificEnthalpy, isothermalCrustCeilingSpecificEnthalpy));
    return std::min(transferredMeltMassKilograms * bridgedMeltSpecificEnthalpy, 0.50 * mantleInternalEnergyJoules);
}

// Exact first-law crust-to-mantle solid transfer enthalpy [J] bridging c_{p,crust} <-> c_{p,mantle} during subduction
// and dense lower-crustal/restite foundering:
//   - When dm << m_crust, transfers dm * e_mantle(T_crust) so arriving solid crust enters the mantle at its exact
//     physical temperature T_crust (avoiding artificial c_{p,crust}/c_{p,mantle} temperature crashes or spikes).
//   - Smoothly blends toward crustSpecificEnergy as remainingCrustMass -> 0 so complete crustal removal transfers 100%
//     of crustInternalEnergyJoules without stranding energy in a zero-mass crust or overheating vanishing crust.
//   - Caller subtracts energy from crustInternalEnergyJoules and adds +energy to mantleInternalEnergyJoules (exact 0).
[[nodiscard]] inline double computeConservativeCrustToMantleTransferEnergyJoules(
    double crustTemperatureKelvin, double crustSpecificEnergyJoulesPerKilogram, double totalCrustMassKilograms,
    double crustInternalEnergyJoules, double transferredSolidMassKilograms) noexcept {
    if (!(transferredSolidMassKilograms > 0.0) || !(crustInternalEnergyJoules > 0.0) ||
        !(totalCrustMassKilograms > 0.0)) {
        return 0.0;
    }
    if (transferredSolidMassKilograms >= totalCrustMassKilograms * (1.0 - 1.0e-12)) {
        return crustInternalEnergyJoules;
    }
    const double targetMantleSpecificEnthalpy =
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(crustTemperatureKelvin);
    const double remainingCrustFraction =
        std::clamp((totalCrustMassKilograms - transferredSolidMassKilograms) / totalCrustMassKilograms, 0.0, 1.0);
    const double bridgedSpecificEnthalpy =
        crustSpecificEnergyJoulesPerKilogram +
        remainingCrustFraction * (targetMantleSpecificEnthalpy - crustSpecificEnergyJoulesPerKilogram);
    return std::clamp(transferredSolidMassKilograms * bridgedSpecificEnthalpy, 0.0, crustInternalEnergyJoules);
}

inline void refreshAtmosphereHydrostaticStateFromColumns(planetColumns::PlanetColumns& columns) noexcept {
    const double gravityMetersPerSecondSquared = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double surfaceAreaSquareMeters = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    double referenceTemperatureKelvin = 288.0;
    const std::size_t columnCount = columns.surfaceTemperatureKelvin.size();
    if (columnCount > 0U) {
        world::CompensatedSum weightedTemperature{};
        world::CompensatedSum totalWeight{};
        const bool hasSolidAngles = columns.grid && (columns.grid->cellSolidAnglesSteradians.size() == columnCount);
        for (std::size_t cellIndex = 0U; cellIndex < columnCount; ++cellIndex) {
            const double weight = hasSolidAngles ? columns.grid->cellSolidAnglesSteradians[cellIndex] : 1.0;
            world::accumulate(weightedTemperature, weight * columns.surfaceTemperatureKelvin[cellIndex]);
            world::accumulate(totalWeight, weight);
        }
        const double weightSum = world::combined(totalWeight);
        if (weightSum > 0.0) {
            referenceTemperatureKelvin = std::clamp(world::combined(weightedTemperature) / weightSum, 50.0, 6000.0);
        }
    }
    columnAtmosphere::refreshHydrostaticAtmosphereState(columns.atmosphere, gravityMetersPerSecondSquared,
                                                        surfaceAreaSquareMeters, referenceTemperatureKelvin);
}

// Reconciles vegetation carbon destroyed by resurfacing or slab subduction with the planetary atmosphere
// via oxidizeOrBuryDestroyedVegetationCarbon (oxidizing to CO2 under available O2, burying only anoxic remainder)
// and refreshes hydrostatic Dalton partial pressures when atmosphere is enabled.
inline void reconcileTectonicDestroyedVegetationCarbon(planetColumns::PlanetColumns& columns,
                                                       double destroyedVegetationCarbonKilograms) noexcept {
    if (!(destroyedVegetationCarbonKilograms > 0.0)) {
        return;
    }
    const double oxidizedCarbonKilograms =
        atmosphereState::oxidizeOrBuryDestroyedVegetationCarbon(columns.atmosphere, destroyedVegetationCarbonKilograms);
    if (oxidizedCarbonKilograms > 0.0 && columns.parameters.enableAtmosphere) {
        refreshAtmosphereHydrostaticStateFromColumns(columns);
    }
}

// Computes a race-free upper bound [J/kg CaO] for transferring carried carbonate enthalpy into mantle columns during
// parallel subduction/delamination recycling without ever driving volatileAndAtmosphereInternalEnergyJoules negative.
[[nodiscard]] inline double computeSafeSubductionCationEnthalpyPerKilogram(
    const planetColumns::PlanetColumns& columns) noexcept {
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules > 0.0) ||
        !(columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0)) {
        return 0.0;
    }
    const double maximumCalciumOxideMass = columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms *
                                           atmosphereState::stoichiometricCarbonateCationMassPerCarbonDioxideMass;
    const double carriedSpecificEnthalpy = atmosphereState::crustalCarbonateSpecificHeatJoulesPerKilogramKelvin * 300.0;
    const double reservoirCeiling =
        (0.25 * columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules) / std::max(maximumCalciumOxideMass, 1.0);
    return std::min(carriedSpecificEnthalpy, reservoirCeiling);
}

// Reconciles actual local carbonate CO2, evaporite salt, crustal pore fluid, and dissolved solutes removed from
// subducted or delaminated stratigraphic horizons back into conserved planetary reservoirs with zero mass/energy drift.
inline void reconcileTectonicRecycledCarbonateAndPoreFluid(
    planetColumns::PlanetColumns& columns, double recycledCarbonateCarbonDioxideKilograms,
    double recycledPoreFluidMassKilograms, double recycledEvaporiteSaltKilograms = 0.0,
    const planetColumns::SurfaceFluidAndSoluteExchange& recycledSurfaceExchange = {},
    double deltaVolatileInternalEnergyJoules = 0.0) noexcept {
    bool atmosphereGasChanged = false;
    if (recycledCarbonateCarbonDioxideKilograms > 0.0) {
        const double availableCrustCarbonate =
            std::max(0.0, columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms);
        const double transferredCarbonate = std::min(availableCrustCarbonate, recycledCarbonateCarbonDioxideKilograms);
        columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms =
            std::max(0.0, availableCrustCarbonate - transferredCarbonate);
        if (columns.parameters.enableAtmosphere) {
            columns.atmosphere.atmosphericCarbonDioxideMassKilograms += transferredCarbonate;
            atmosphereGasChanged = transferredCarbonate > 0.0;
        } else {
            // Airless planets must keep atmospheric gas identically zero; return subducted/delaminated CO2 to mantle.
            columns.atmosphere.mantleCarbonDioxideMassKilograms += transferredCarbonate;
        }
    }
    if (recycledEvaporiteSaltKilograms > 0.0) {
        columns.atmosphere.mantleSaltMassKilograms += recycledEvaporiteSaltKilograms;
    }
    if (recycledPoreFluidMassKilograms > 0.0 && columns.parameters.enableAtmosphere) {
        columns.atmosphere.condensedSurfaceWaterMassKilograms += recycledPoreFluidMassKilograms;
    }
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(columns, recycledSurfaceExchange);
    if (deltaVolatileInternalEnergyJoules != 0.0) {
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules = std::max(
            0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules + deltaVolatileInternalEnergyJoules);
    }
    if (atmosphereGasChanged && columns.parameters.enableAtmosphere) {
        refreshAtmosphereHydrostaticStateFromColumns(columns);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
