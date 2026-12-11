#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::test {

[[nodiscard]] inline bool hasConservedInventories(const secularThermal::SecularThermalPlanetState& state) noexcept {
    using namespace secularThermal;
    double mantleCrustAndSkinEnergyJoules = 0.0;
    double totalSilicateMassKilograms = 0.0;
    double totalRadiogenicMassKilograms = 0.0;
    if (!state.grid || state.cells.empty() || state.cells.size() != state.grid->totalCellCount ||
        state.crust.cells.size() != state.cells.size()) {
        return false;
    }
    const double lowerMantleColumnMass =
        lowerMantleMassFraction * (mantleTotalMassKilograms / state.grid->totalSurfaceAreaSquareMeters);
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double area = state.grid->cellAreasSquareMeters[cellIndex];
        const auto& crust = state.crust.cells[cellIndex];
        const double crustEnthalpy = crust.crustColumnEnthalpyJoulesPerSquareMeter;
        const double crustMass = crust.oceanicBasaltMassPerSquareMeter + crust.continentalFelsicMassPerSquareMeter +
                                 crust.sedimentMassPerSquareMeter;
        const double crustRadiogenic = crust.crustRadiogenicMassPerSquareMeter;
        const double columnEnthalpy = cell.upperMantleColumnEnthalpyJoulesPerSquareMeter +
                                      cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter + crustEnthalpy;
        mantleCrustAndSkinEnergyJoules +=
            (columnEnthalpy + surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * cell.surfaceTemperatureKelvin) * area;
        totalSilicateMassKilograms +=
            (cell.upperMantleColumnMassKilogramsPerSquareMeter + lowerMantleColumnMass + crustMass) * area;
        totalRadiogenicMassKilograms += (cell.upperMantleRadiogenicMassPerSquareMeter +
                                         cell.lowerMantleRadiogenicMassPerSquareMeter + crustRadiogenic) *
                                        area;
    }
    const double independentTotalEnergy = mantleCrustAndSkinEnergyJoules + state.core.coreEnthalpyJoules;
    const double independentMismatch = std::abs(independentTotalEnergy - state.ledger.currentTotalEnergyJoules) /
                                       std::max(std::abs(independentTotalEnergy), 1.0);
    const double independentMassMismatch =
        std::abs(totalSilicateMassKilograms - mantleTotalMassKilograms) / mantleTotalMassKilograms;
    const double independentRadiogenicMismatch =
        std::abs(totalRadiogenicMassKilograms - mantleTotalMassKilograms) / mantleTotalMassKilograms;
    return independentMismatch < 1.0e-14 && independentMassMismatch < 1.0e-12 &&
           independentRadiogenicMismatch < 1.0e-12;
}

[[nodiscard]] inline bool hasClosedLedgerAndIndependentEnergy(
    const secularThermal::SecularThermalPlanetState& state) noexcept {
    return state.ledger.allSubstepsWithinEnergyTolerance && state.ledger.energyBalanceWithinTolerance &&
           std::abs(state.ledger.relativeEnergyBalanceResidual) < 1.0e-11 &&
           state.ledger.accumulatedAbsoluteRelativeEnergyResidual < 1.0e-11 &&
           state.ledger.maximumSubstepRelativeEnergyResidual < 1.0e-11 &&
           state.ledger.accumulatedAbsoluteSubstepEnergyResidualJoules >=
               state.ledger.maximumSubstepAbsoluteEnergyResidualJoules &&
           hasConservedInventories(state);
}

[[nodiscard]] inline bool hasZeroClampedMantleViscosity(
    const secularThermal::SecularThermalPlanetState& state) noexcept {
    using namespace secularThermal;
    for (const auto& cell : state.cells) {
        if (!std::isfinite(cell.mantleDynamicViscosityPascalSeconds) ||
            cell.mantleDynamicViscosityPascalSeconds <=
                mantleMinimumConvectiveViscosityPascalSeconds * (1.0 + 1.0e-12) ||
            cell.mantleDynamicViscosityPascalSeconds >=
                mantleMaximumConvectiveViscosityPascalSeconds * (1.0 - 1.0e-12)) {
            return false;
        }
    }
    return !state.cells.empty();
}

[[nodiscard]] inline bool hasConservativeMantleEvolution(
    const secularThermal::SecularThermalPlanetState& state) noexcept {
    if (!state.lastAdvanceSucceeded || !hasClosedLedgerAndIndependentEnergy(state)) {
        return false;
    }
    double netDivergence = 0.0;
    double absoluteDivergence = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const double flux = state.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond *
                            state.grid->cellAreasSquareMeters[cellIndex];
        netDivergence += flux;
        absoluteDivergence += std::abs(flux);
    }
    const double relativeDivergence = absoluteDivergence > 0.0 ? std::abs(netDivergence) / absoluteDivergence : 1.0;
    return relativeDivergence < 1.0e-12 && hasZeroClampedMantleViscosity(state);
}

} // namespace derivean::simulation::test
