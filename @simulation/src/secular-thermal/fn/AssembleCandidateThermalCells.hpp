#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/CandidateThermalAggregation.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStrength.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

// Solid load-bearing thickness of an existing crust column below rheological lockup (Solomatov 2000; Labrosse,
// Hernlund & Coltice 2007): equals full crust thickness for solid rock (phi_crust = 0) and decreases continuously
// via computeSolidRheologicalFraction to 0 at phi_crust >= 0.40, ensuring local cold-crust thermal inertia without
// a discontinuity at rheological lockup.
[[nodiscard]] inline double computeSolidCrustThicknessMeters(const crustEvolution::CrustCellState& crustCell) noexcept {
    if (!std::isfinite(crustCell.crustThicknessMeters) || crustCell.crustThicknessMeters <= 0.0 ||
        !std::isfinite(crustCell.crustMeanTemperatureKelvin) || crustCell.crustMeanTemperatureKelvin <= 0.0) {
        return 0.0;
    }
    const double crustMeltFraction = computeMantleMeltFraction(crustCell.crustMeanTemperatureKelvin);
    return crustCell.crustThicknessMeters * computeSolidRheologicalFraction(crustMeltFraction);
}

// Populate candidateCells thermal fields from post-transport mantle & skin states before tectonic/crust coupling.
[[nodiscard]] inline bool populatePreCrustCandidateThermalCells(const SecularThermalPlanetState& state,
                                                                SecularThermalSubstepWorkspace& scratch,
                                                                double& meanUpperMantleTemperatureOut) noexcept {
    const auto& grid = *state.grid;
    const std::size_t cellCount = state.cells.size();
    double temperatureAreaSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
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
            !std::isfinite(skinSolution.mantleToCrustHeatFluxWattsPerSquareMeter) ||
            !std::isfinite(skinSolution.outgoingLongwaveFluxWattsPerSquareMeter)) {
            return false;
        }
        const double nextUpperMeltFraction = computeMantleMeltFraction(nextUpperTemperature);
        temperatureAreaSum += nextUpperTemperature * cellArea;

        // Sub-crustal convective thermal boundary-layer thickness h_lith(T_u, T_s, g) measured directly from bare
        // mantle heat transfer, isolated from felsic blanketing and transient crustal storage cooling spikes.
        const double mantleBoundaryLayerFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
            nextUpperTemperature, skinSolution.surfaceTemperatureKelvin, nextUpperMeltFraction,
            state.configuration.surfaceGravityMetersPerSecondSquared);

        auto& candidateCell = scratch.candidateCells[cellIndex];
        candidateCell.upperMantleColumnMassKilogramsPerSquareMeter = scratch.upperMantleColumnMasses[cellIndex];
        candidateCell.upperMantleRadiogenicMassPerSquareMeter = scratch.upperMantleRadiogenicMasses[cellIndex];
        candidateCell.lowerMantleRadiogenicMassPerSquareMeter = scratch.lowerMantleRadiogenicMasses[cellIndex];
        candidateCell.upperMantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy;
        candidateCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter = nextLowerEnthalpy;
        candidateCell.mantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy + nextLowerEnthalpy;
        candidateCell.mantlePotentialTemperatureKelvin = nextUpperTemperature;
        candidateCell.lowerMantlePotentialTemperatureKelvin = nextLowerTemperature;
        candidateCell.mantleMeltFraction = nextUpperMeltFraction;
        candidateCell.surfaceTemperatureKelvin = skinSolution.surfaceTemperatureKelvin;
        candidateCell.geothermalHeatFluxWattsPerSquareMeter = skinSolution.geothermalHeatFluxWattsPerSquareMeter;
        candidateCell.mantleToCrustHeatFluxWattsPerSquareMeter = skinSolution.mantleToCrustHeatFluxWattsPerSquareMeter;
        candidateCell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = scratch.coreFluxes[cellIndex];
        candidateCell.absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux;
        candidateCell.outgoingLongwaveFluxWattsPerSquareMeter = skinSolution.outgoingLongwaveFluxWattsPerSquareMeter;
        const double bareMantleLithosphereMeters = computeThermalLithosphereThicknessMeters(
            nextUpperTemperature, skinSolution.surfaceTemperatureKelvin, mantleBoundaryLayerFlux,
            state.configuration.surfaceGravityMetersPerSecondSquared);
        const double solidCrustThicknessMeters =
            computeSolidCrustThicknessMeters(scratch.candidateCrust.cells[cellIndex]);
        candidateCell.thermalLithosphereThicknessMeters = std::min(
            maximumThermalLithosphereThicknessMeters, std::max(bareMantleLithosphereMeters, solidCrustThicknessMeters));
    }
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;
    meanUpperMantleTemperatureOut = temperatureAreaSum * inverseTotalArea;
    return std::isfinite(meanUpperMantleTemperatureOut);
}

// Re-invert post-crust-exchange upper-mantle temperatures & viscosities and aggregate exact unified 5-reservoir
// (core + lower mantle + upper mantle + crust + surface skin) planetary energy deltas for the conservation ledger.
[[nodiscard]] inline bool finalizeCandidateThermalCellsAndEnergy(const SecularThermalPlanetState& state,
                                                                 double stepDeltaSeconds,
                                                                 SecularThermalSubstepWorkspace& scratch,
                                                                 CandidateThermalAggregation& aggregation) noexcept {
    aggregation = {};
    const auto& grid = *state.grid;
    const std::size_t cellCount = state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& previousCell = state.cells[cellIndex];
        const auto& previousCrust = state.crust.cells[cellIndex];
        const auto& nextCrust = scratch.candidateCrust.cells[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const auto& skinSolution = scratch.skinSolutions[cellIndex];
        const double nextUpperMass = scratch.upperMantleColumnMasses[cellIndex];
        const double nextUpperEnthalpy = scratch.upperMantleEnthalpies[cellIndex];
        const double nextLowerEnthalpy = scratch.lowerMantleEnthalpies[cellIndex];
        const double nextCrustEnthalpy = nextCrust.crustColumnEnthalpyJoulesPerSquareMeter;
        const double nextUpperRadiogenic = scratch.upperMantleRadiogenicMasses[cellIndex];
        const double nextLowerRadiogenic = scratch.lowerMantleRadiogenicMasses[cellIndex];
        if (!std::isfinite(nextUpperMass) || nextUpperMass <= 0.0 || !std::isfinite(nextUpperEnthalpy) ||
            !std::isfinite(nextLowerEnthalpy) || !std::isfinite(nextCrustEnthalpy) || nextCrustEnthalpy < 0.0 ||
            !std::isfinite(nextUpperRadiogenic) || nextUpperRadiogenic < 0.0 || !std::isfinite(nextLowerRadiogenic) ||
            nextLowerRadiogenic < 0.0) {
            return false;
        }

        const auto upperLayer = buildMantleLayerThermalParameters(nextUpperMass);
        const double nextUpperTemperature = invertMantleLayerTemperatureFastKelvin(
            nextUpperEnthalpy, upperLayer, scratch.candidateCells[cellIndex].mantlePotentialTemperatureKelvin);
        if (!std::isfinite(nextUpperTemperature)) {
            return false;
        }
        const double nextUpperMeltFraction = computeMantleMeltFraction(nextUpperTemperature);

        const double cellStoredDeltaPerSquareMeter =
            (nextUpperEnthalpy - previousCell.upperMantleColumnEnthalpyJoulesPerSquareMeter) +
            (nextLowerEnthalpy - previousCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter) +
            (nextCrustEnthalpy - previousCrust.crustColumnEnthalpyJoulesPerSquareMeter) +
            surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * skinSolution.surfaceTemperatureDeltaKelvin;
        aggregation.stepMantleAndSkinEnergyChangeJoules += cellStoredDeltaPerSquareMeter * cellArea;
        const double columnMantleEnthalpy = nextUpperEnthalpy + nextLowerEnthalpy;
        aggregation.candidateMantleAndSkinEnergyJoules +=
            (columnMantleEnthalpy + nextCrustEnthalpy +
             surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * skinSolution.surfaceTemperatureKelvin) *
            cellArea;
        aggregation.stepRadiogenicEnergyJoules += scratch.cellRadiogenicEnergiesPerSquareMeter[cellIndex] * cellArea;
        aggregation.stepSolarAbsorbedEnergyJoules +=
            scratch.absorbedSolarFluxes[cellIndex] * cellArea * stepDeltaSeconds;
        aggregation.stepRadiatedEnergyJoules +=
            skinSolution.outgoingLongwaveFluxWattsPerSquareMeter * cellArea * stepDeltaSeconds;
        aggregation.stepMeltFractionAreaSum += nextUpperMeltFraction * cellArea;
        aggregation.stepUpperMantleTemperatureAreaSum += nextUpperTemperature * cellArea;
        if (nextCrust.crustThicknessMeters >= 1.0 && nextCrust.crustMeanTemperatureKelvin > 0.0) {
            aggregation.stepSolidCrustTemperatureAreaSum += nextCrust.crustMeanTemperatureKelvin * cellArea;
            aggregation.stepSolidCrustAreaSum += cellArea;
        }

        const double mantleBoundaryLayerFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
            nextUpperTemperature, skinSolution.surfaceTemperatureKelvin, nextUpperMeltFraction,
            state.configuration.surfaceGravityMetersPerSecondSquared);
        scratch.upperMantleTemperatures[cellIndex] = nextUpperTemperature;
        auto& candidateCell = scratch.candidateCells[cellIndex];
        candidateCell.upperMantleColumnMassKilogramsPerSquareMeter = nextUpperMass;
        candidateCell.upperMantleRadiogenicMassPerSquareMeter = nextUpperRadiogenic;
        candidateCell.lowerMantleRadiogenicMassPerSquareMeter = nextLowerRadiogenic;
        candidateCell.upperMantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy;
        candidateCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter = nextLowerEnthalpy;
        candidateCell.mantleColumnEnthalpyJoulesPerSquareMeter = columnMantleEnthalpy;
        candidateCell.mantlePotentialTemperatureKelvin = nextUpperTemperature;
        candidateCell.mantleMeltFraction = nextUpperMeltFraction;
        const bool wasLocallySolid = tectonicPlates::isLocallySolidLithosphereCell(candidateCell);
        const double bareMantleLithosphereMeters = computeThermalLithosphereThicknessMeters(
            nextUpperTemperature, skinSolution.surfaceTemperatureKelvin, mantleBoundaryLayerFlux,
            state.configuration.surfaceGravityMetersPerSecondSquared);
        const double solidCrustThicknessMeters =
            computeSolidCrustThicknessMeters(scratch.candidateCrust.cells[cellIndex]);
        candidateCell.thermalLithosphereThicknessMeters = std::min(
            maximumThermalLithosphereThicknessMeters, std::max(bareMantleLithosphereMeters, solidCrustThicknessMeters));
        if (wasLocallySolid != tectonicPlates::isLocallySolidLithosphereCell(candidateCell)) {
            aggregation.solidLithosphereMaskChanged = true;
        }
        candidateCell.mantleDynamicViscosityPascalSeconds =
            computeMantleDynamicViscosityPascalSeconds(nextUpperTemperature);
    }
    return std::isfinite(aggregation.stepMeltFractionAreaSum) &&
           std::isfinite(aggregation.candidateMantleAndSkinEnergyJoules);
}

} // namespace derivean::simulation::secularThermal
