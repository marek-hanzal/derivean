#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveImplicitCrustAndSurfaceSkin.hpp"
#include "secular-thermal/schema/ImplicitCrustSurfaceSkinInput.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"

#include <cstddef>

namespace derivean::simulation::secularThermal {

// Stage candidate crust and solve the coupled 3-node implicit vertical thermal balance
// (Upper Mantle <-> Crust <-> Surface Skin) across every SCVT column.
[[nodiscard]] inline bool applySecularVerticalColumnStep(const SecularThermalPlanetState& state,
                                                         double baseUpperMantleColumnMass,
                                                         double intervalRadiogenicSpecificEnergy,
                                                         double endInstantaneousRadiogenicPower, double solarConstant,
                                                         double stepDeltaSeconds,
                                                         SecularThermalSubstepWorkspace& scratch) {
    const std::size_t cellCount = state.cells.size();
    if (state.crust.cells.size() != cellCount || state.cellInsolationWeightFactors.size() != cellCount) {
        return false;
    }
    const double inverseStepDeltaSeconds = 1.0 / stepDeltaSeconds;
    scratch.candidateCrust = state.crust;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        auto& crustCell = scratch.candidateCrust.cells[cellIndex];
        const double upperMass = cell.upperMantleColumnMassKilogramsPerSquareMeter > 0.0
                                     ? cell.upperMantleColumnMassKilogramsPerSquareMeter
                                     : baseUpperMantleColumnMass;
        const double upperRadiogenicMass = cell.upperMantleRadiogenicMassPerSquareMeter;
        const double lowerRadiogenicMass = cell.lowerMantleRadiogenicMassPerSquareMeter;
        const double crustRadiogenicMass = crustEvolution::computeCrustRadiogenicMassPerSquareMeter(crustCell);
        const double upperRadiogenicEnergy = upperRadiogenicMass * intervalRadiogenicSpecificEnergy;
        const double lowerRadiogenicEnergy = lowerRadiogenicMass * intervalRadiogenicSpecificEnergy;
        const double crustRadiogenicEnergy = crustRadiogenicMass * intervalRadiogenicSpecificEnergy;
        const double upperRadiogenicFlux = upperRadiogenicEnergy * inverseStepDeltaSeconds;
        const double crustRadiogenicFlux = crustRadiogenicEnergy * inverseStepDeltaSeconds;
        const double absorbedSolarFlux =
            (1.0 - bareSilicateBondAlbedo) * solarConstant * state.cellInsolationWeightFactors[cellIndex];
        const double crustMass = crustEvolution::computeCrustColumnMassKilogramsPerSquareMeter(crustCell);
        const bool hasSolidCrust = crustMass > crustEvolution::minimumCrustMassColumnKilogramsPerSquareMeter;
        const double basaltThickness = hasSolidCrust ? crustEvolution::computeBasaltThicknessMeters(crustCell) : 0.0;
        const double crustTotalThickness = hasSolidCrust ? crustCell.crustThicknessMeters : 0.0;
        const double felsicAndSedimentResistance =
            hasSolidCrust ? crustEvolution::computeContinentalAndSedimentThermalResistance(crustCell) : 0.0;

        const auto skinSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
            .previousSurfaceTemperatureKelvin = cell.surfaceTemperatureKelvin,
            .upperMantlePotentialTemperatureKelvin = cell.mantlePotentialTemperatureKelvin,
            .upperMantleMeltFraction = cell.mantleMeltFraction,
            .upperMantleColumnMassKilogramsPerSquareMeter = upperMass,
            .upperMantleColumnEnthalpyJoulesPerSquareMeter = cell.upperMantleColumnEnthalpyJoulesPerSquareMeter,
            .upperMantleRadiogenicFluxWattsPerSquareMeter = upperRadiogenicFlux,
            .crustColumnMassKilogramsPerSquareMeter = hasSolidCrust ? crustMass : 0.0,
            .crustColumnEnthalpyJoulesPerSquareMeter =
                hasSolidCrust ? crustCell.crustColumnEnthalpyJoulesPerSquareMeter : 0.0,
            .crustMeanTemperatureKelvin = hasSolidCrust ? crustCell.crustMeanTemperatureKelvin : 0.0,
            .crustBasaltThicknessMeters = basaltThickness,
            .crustTotalThicknessMeters = crustTotalThickness,
            .crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt = felsicAndSedimentResistance,
            .crustRadiogenicFluxWattsPerSquareMeter = hasSolidCrust ? crustRadiogenicFlux : 0.0,
            .absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux,
            .stepDeltaSeconds = stepDeltaSeconds,
            .surfaceGravityMetersPerSecondSquared = state.configuration.surfaceGravityMetersPerSecondSquared,
        });
        if (!skinSolution.converged) {
            return false;
        }
        scratch.upperMantleColumnMasses[cellIndex] = upperMass;
        scratch.upperMantleRadiogenicMasses[cellIndex] = upperRadiogenicMass;
        scratch.lowerMantleRadiogenicMasses[cellIndex] = lowerRadiogenicMass;
        scratch.absorbedSolarFluxes[cellIndex] = absorbedSolarFlux;
        scratch.cellRadiogenicEnergiesPerSquareMeter[cellIndex] =
            lowerRadiogenicEnergy + upperRadiogenicEnergy + crustRadiogenicEnergy;
        scratch.cellCrustRadiogenicFluxesWattsPerSquareMeter[cellIndex] = crustRadiogenicFlux;
        scratch.skinSolutions[cellIndex] = skinSolution;
        scratch.lowerMantleEnthalpies[cellIndex] =
            cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter + lowerRadiogenicEnergy;
        if (hasSolidCrust) {
            // Cancellation-free 3-node energy conservation: delta_H_u + delta_H_c = (P_u + P_c - q_surface) * dt.
            scratch.upperMantleEnthalpies[cellIndex] =
                cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + upperRadiogenicEnergy -
                (skinSolution.geothermalHeatFluxWattsPerSquareMeter * stepDeltaSeconds +
                 skinSolution.crustNetConductiveEnergyJoulesPerSquareMeter);
            crustCell.crustColumnEnthalpyJoulesPerSquareMeter +=
                crustRadiogenicEnergy + skinSolution.crustNetConductiveEnergyJoulesPerSquareMeter;
            crustEvolution::refreshCrustTemperatureAndRadiogenicFlux(crustCell, endInstantaneousRadiogenicPower);
        } else {
            // Bare/molten planet: any residual radiogenic energy stays in upper mantle (zero when crustRadiogenic ==
            // 0).
            scratch.upperMantleEnthalpies[cellIndex] =
                cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + upperRadiogenicEnergy + crustRadiogenicEnergy -
                skinSolution.geothermalHeatFluxWattsPerSquareMeter * stepDeltaSeconds;
        }
        scratch.upperMantleTemperatures[cellIndex] = cell.mantlePotentialTemperatureKelvin;
        scratch.lowerMantleTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        scratch.preCoreLowerTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        scratch.lowerMeltFractions[cellIndex] = computeMantleMeltFraction(cell.lowerMantlePotentialTemperatureKelvin);
        scratch.startConvectionPotentials[cellIndex] = cell.mantleConvectionPotentialPascals;
        scratch.startDynamicViscosities[cellIndex] = cell.mantleDynamicViscosityPascalSeconds;
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
