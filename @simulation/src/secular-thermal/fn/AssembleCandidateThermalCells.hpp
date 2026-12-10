#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/CandidateThermalAggregation.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"

#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

// Validate candidate per-cell enthalpies, temperatures, and fluxes, populate scratch.candidateCells, and aggregate
// planetary energy deltas for the substep conservation ledger. Returns false on any non-finite value.
[[nodiscard]] inline bool assembleCandidateThermalCells(const SecularThermalPlanetState& state,
                                                        double totalRadiogenicEnergyPerSquareMeter,
                                                        double stepDeltaSeconds,
                                                        SecularThermalSubstepWorkspace& scratch,
                                                        CandidateThermalAggregation& aggregation) noexcept {
    aggregation = {};
    const auto& grid = *state.grid;
    const std::size_t cellCount = state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& previousCell = state.cells[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const auto& skinSolution = scratch.skinSolutions[cellIndex];
        const double absorbedSolarFlux = scratch.absorbedSolarFluxes[cellIndex];
        const double nextUpperEnthalpy = scratch.upperMantleEnthalpies[cellIndex];
        const double nextLowerEnthalpy = scratch.lowerMantleEnthalpies[cellIndex];
        const double nextUpperTemperature = scratch.upperMantleTemperatures[cellIndex];
        const double nextLowerTemperature = scratch.lowerMantleTemperatures[cellIndex];
        if (!std::isfinite(nextUpperEnthalpy) || !std::isfinite(nextLowerEnthalpy) ||
            !std::isfinite(nextUpperEnthalpy + nextLowerEnthalpy) || !std::isfinite(nextUpperTemperature) ||
            !std::isfinite(nextLowerTemperature) || !std::isfinite(scratch.coreFluxes[cellIndex]) ||
            !std::isfinite(absorbedSolarFlux) || !std::isfinite(skinSolution.surfaceTemperatureKelvin) ||
            !std::isfinite(skinSolution.geothermalHeatFluxWattsPerSquareMeter) ||
            !std::isfinite(skinSolution.outgoingLongwaveFluxWattsPerSquareMeter)) {
            return false;
        }
        const double cellStoredDeltaPerSquareMeter =
            (nextUpperEnthalpy - previousCell.upperMantleColumnEnthalpyJoulesPerSquareMeter) +
            (nextLowerEnthalpy - previousCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter) +
            surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin *
                (skinSolution.surfaceTemperatureKelvin - previousCell.surfaceTemperatureKelvin);
        aggregation.stepMantleAndSkinEnergyChangeJoules += cellStoredDeltaPerSquareMeter * cellArea;
        const double columnMantleEnthalpy = nextUpperEnthalpy + nextLowerEnthalpy;
        aggregation.candidateMantleAndSkinEnergyJoules +=
            (columnMantleEnthalpy +
             surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * skinSolution.surfaceTemperatureKelvin) *
            cellArea;
        const double nextUpperMeltFraction = computeMantleMeltFraction(nextUpperTemperature);
        aggregation.stepRadiogenicEnergyJoules += totalRadiogenicEnergyPerSquareMeter * cellArea;
        aggregation.stepSolarAbsorbedEnergyJoules += absorbedSolarFlux * cellArea * stepDeltaSeconds;
        aggregation.stepRadiatedEnergyJoules +=
            skinSolution.outgoingLongwaveFluxWattsPerSquareMeter * cellArea * stepDeltaSeconds;
        aggregation.stepMeltFractionAreaSum += nextUpperMeltFraction * cellArea;
        aggregation.stepUpperMantleTemperatureAreaSum += nextUpperTemperature * cellArea;

        auto& candidateCell = scratch.candidateCells[cellIndex];
        candidateCell.upperMantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy;
        candidateCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter = nextLowerEnthalpy;
        candidateCell.mantleColumnEnthalpyJoulesPerSquareMeter = columnMantleEnthalpy;
        candidateCell.mantlePotentialTemperatureKelvin = nextUpperTemperature;
        candidateCell.lowerMantlePotentialTemperatureKelvin = nextLowerTemperature;
        candidateCell.mantleMeltFraction = nextUpperMeltFraction;
        candidateCell.surfaceTemperatureKelvin = skinSolution.surfaceTemperatureKelvin;
        candidateCell.geothermalHeatFluxWattsPerSquareMeter = skinSolution.geothermalHeatFluxWattsPerSquareMeter;
        candidateCell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = scratch.coreFluxes[cellIndex];
        candidateCell.absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux;
        candidateCell.outgoingLongwaveFluxWattsPerSquareMeter = skinSolution.outgoingLongwaveFluxWattsPerSquareMeter;
        candidateCell.thermalLithosphereThicknessMeters =
            computeThermalLithosphereThicknessMeters(nextUpperTemperature, skinSolution.surfaceTemperatureKelvin,
                                                     skinSolution.geothermalHeatFluxWattsPerSquareMeter);
    }
    return std::isfinite(aggregation.stepMeltFractionAreaSum);
}

} // namespace derivean::simulation::secularThermal
