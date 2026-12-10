#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"
#include "secular-thermal/fn/UpdateSecularEnergyLedger.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

bool executeSecularThermalSubstep(SecularThermalPlanetState& state, double stepDeltaSeconds,
                                  double exactEndElapsedSeconds,
                                  const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration,
                                  const interior::PlanetInteriorConfiguration& interiorConfiguration,
                                  SecularThermalSubstepWorkspace& scratch) {
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 || !std::isfinite(exactEndElapsedSeconds) ||
        !std::isfinite(state.elapsedSeconds) || !(exactEndElapsedSeconds > state.elapsedSeconds)) {
        return false;
    }

    const auto& grid = *state.grid;
    const std::size_t cellCount = state.cells.size();
    const double mantleColumnMass = mantleTotalMassKilograms / grid.totalSurfaceAreaSquareMeters;
    const double upperMantleColumnMass = upperMantleMassFraction * mantleColumnMass;
    const double lowerMantleColumnMass = lowerMantleMassFraction * mantleColumnMass;
    const double actualCoreToSurfaceAreaRatio = computeCoreToSurfaceAreaRatio(grid.totalSurfaceAreaSquareMeters);
    const double minimumUpperMantleEnthalpy =
        computeMantleColumnEnthalpyJoulesPerSquareMeter(minimumPhysicalTemperatureKelvin, upperMantleColumnMass);

    const double totalRadiogenicEnergyPerSquareMeter =
        mantleColumnMass * interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
                               interiorConfiguration, state.elapsedSeconds, stepDeltaSeconds);
    const double upperRadiogenicEnergyPerSquareMeter = upperMantleMassFraction * totalRadiogenicEnergyPerSquareMeter;
    const double lowerRadiogenicEnergyPerSquareMeter =
        totalRadiogenicEnergyPerSquareMeter - upperRadiogenicEnergyPerSquareMeter;

    const double midpointAgeSeconds =
        state.configuration.enableEvolvingSolarConstant ? (state.elapsedSeconds + 0.5 * stepDeltaSeconds) : 0.0;
    const double solarConstant =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, midpointAgeSeconds).solarConstantWattsPerSquareMeter;

    // 1. Solve implicit radiative surface skin & upper-mantle geothermal heat flux for every cell.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double absorbedSolarFlux =
            (1.0 - bareSilicateBondAlbedo) * solarConstant * state.cellInsolationWeightFactors[cellIndex];
        const double availableUpperEnthalpy =
            cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + upperRadiogenicEnergyPerSquareMeter;
        const double maximumAllowableGeothermalFlux =
            std::max(0.0, (availableUpperEnthalpy - minimumUpperMantleEnthalpy) / stepDeltaSeconds);

        const auto skinSolution = solveImplicitSurfaceSkinTemperatureKelvin(
            cell.surfaceTemperatureKelvin, cell.mantlePotentialTemperatureKelvin, cell.mantleMeltFraction,
            absorbedSolarFlux, maximumAllowableGeothermalFlux, stepDeltaSeconds);
        if (!skinSolution.converged) {
            return false;
        }
        scratch.absorbedSolarFluxes[cellIndex] = absorbedSolarFlux;
        scratch.skinSolutions[cellIndex] = skinSolution;
        scratch.upperMantleEnthalpies[cellIndex] =
            availableUpperEnthalpy - skinSolution.geothermalHeatFluxWattsPerSquareMeter * stepDeltaSeconds;
        scratch.lowerMantleEnthalpies[cellIndex] =
            cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter + lowerRadiogenicEnergyPerSquareMeter;
        scratch.upperMantleTemperatures[cellIndex] = cell.mantlePotentialTemperatureKelvin;
        scratch.lowerMantleTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        scratch.preCoreLowerTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        scratch.lowerMeltFractions[cellIndex] = computeMantleMeltFraction(cell.lowerMantlePotentialTemperatureKelvin);
        scratch.startConvectionPotentials[cellIndex] = cell.mantleConvectionPotentialPascals;
        scratch.startDynamicViscosities[cellIndex] = cell.mantleDynamicViscosityPascalSeconds;
    }

    // 2. Solve implicit per-contact bidirectional 2nd-law coupled core-to-lower-mantle heat transfer.
    double stepCoreTransferredEnergyJoules = 0.0;
    if (state.configuration.enableCoreHeatFlux) {
        stepCoreTransferredEnergyJoules = solveCoupledCoreMantleTransferJoules(
            state.core.coreMantleBoundaryTemperatureKelvin, state.core.coreEnthalpyJoules,
            scratch.lowerMantleEnthalpies, scratch.lowerMeltFractions, grid.cellAreasSquareMeters,
            lowerMantleColumnMass, actualCoreToSurfaceAreaRatio, stepDeltaSeconds, scratch.preCoreLowerTemperatures,
            scratch.coreFluxes);
    } else {
        std::fill(scratch.coreFluxes.begin(), scratch.coreFluxes.end(), 0.0);
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        scratch.lowerMantleEnthalpies[cellIndex] += scratch.coreFluxes[cellIndex] * stepDeltaSeconds;
    }

    // 3. Apply conservative 2-layer Boussinesq convection advection, lateral diffusion, and vertical mixing.
    if (!applyConservativeMantleTransport(
            grid, state.configuration, stepDeltaSeconds, state.rootMeanSquareMantleSpeedMetersPerSecond,
            upperMantleColumnMass, lowerMantleColumnMass, scratch.startConvectionPotentials,
            scratch.startDynamicViscosities, scratch.upperMantleEnthalpies, scratch.lowerMantleEnthalpies,
            scratch.upperMantleTemperatures, scratch.lowerMantleTemperatures, scratch.convectionWorkspace)) {
        return false;
    }

    // 4. Validate all candidate scalars and solve the next convection potential atomically before mutating state.
    if (!std::isfinite(stepCoreTransferredEnergyJoules)) {
        return false;
    }
    const double nextCoreEnthalpyJoules = state.core.coreEnthalpyJoules - stepCoreTransferredEnergyJoules;
    const double nextCoreTemperatureKelvin = invertCoreTemperatureFromEnthalpyKelvin(nextCoreEnthalpyJoules);
    const double nextInnerCoreRadiusMeters = computeInnerCoreRadiusMeters(nextCoreTemperatureKelvin);
    const double nextInnerCoreMassKilograms = computeInnerCoreMassKilograms(nextCoreTemperatureKelvin);
    if (!std::isfinite(nextCoreEnthalpyJoules) || !std::isfinite(nextCoreTemperatureKelvin) ||
        !std::isfinite(nextInnerCoreRadiusMeters) || !std::isfinite(nextInnerCoreMassKilograms)) {
        return false;
    }
    double stepRadiogenicEnergyJoules = 0.0;
    double stepSolarAbsorbedEnergyJoules = 0.0;
    double stepRadiatedEnergyJoules = 0.0;
    double stepMantleAndSkinEnergyChangeJoules = 0.0;
    double candidateMantleAndSkinEnergyJoules = 0.0;
    double stepMeltFractionAreaSum = 0.0;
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
        stepMantleAndSkinEnergyChangeJoules += cellStoredDeltaPerSquareMeter * cellArea;
        const double columnMantleEnthalpy = nextUpperEnthalpy + nextLowerEnthalpy;
        candidateMantleAndSkinEnergyJoules +=
            (columnMantleEnthalpy +
             surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * skinSolution.surfaceTemperatureKelvin) *
            cellArea;
        stepRadiogenicEnergyJoules += totalRadiogenicEnergyPerSquareMeter * cellArea;
        stepSolarAbsorbedEnergyJoules += absorbedSolarFlux * cellArea * stepDeltaSeconds;
        stepRadiatedEnergyJoules += skinSolution.outgoingLongwaveFluxWattsPerSquareMeter * cellArea * stepDeltaSeconds;
        stepMeltFractionAreaSum += computeMantleMeltFraction(nextUpperTemperature) * cellArea;
    }

    const double stepStoredEnergyChangeJoules =
        stepMantleAndSkinEnergyChangeJoules + (nextCoreEnthalpyJoules - state.core.coreEnthalpyJoules);
    const double candidateTotalStoredEnergyJoules = candidateMantleAndSkinEnergyJoules + nextCoreEnthalpyJoules;

    SecularThermalEnergyLedger nextLedger{};
    if (!std::isfinite(stepMeltFractionAreaSum) ||
        !tryAdvanceSecularSubstepLedger(state.ledger, candidateTotalStoredEnergyJoules, stepStoredEnergyChangeJoules,
                                        stepRadiogenicEnergyJoules, stepSolarAbsorbedEnergyJoules,
                                        stepRadiatedEnergyJoules, stepCoreTransferredEnergyJoules, nextLedger)) {
        return false;
    }

    bool hasActiveConvectionFlow = false;
    if (!evaluateCandidateMantleConvectionPotential(grid, state.configuration, scratch.upperMantleTemperatures,
                                                    scratch.lowerMantleTemperatures, scratch.startConvectionPotentials,
                                                    scratch.convectionWorkspace, hasActiveConvectionFlow)) {
        return false;
    }

    // 5. Non-failing atomic commit of cells, iron core, energy ledger, clock, and convection velocities.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = state.cells[cellIndex];
        const auto& skinSolution = scratch.skinSolutions[cellIndex];
        const double nextUpperEnthalpy = scratch.upperMantleEnthalpies[cellIndex];
        const double nextLowerEnthalpy = scratch.lowerMantleEnthalpies[cellIndex];
        const double nextUpperTemperature = scratch.upperMantleTemperatures[cellIndex];

        cell.upperMantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy;
        cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter = nextLowerEnthalpy;
        cell.mantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy + nextLowerEnthalpy;
        cell.mantlePotentialTemperatureKelvin = nextUpperTemperature;
        cell.lowerMantlePotentialTemperatureKelvin = scratch.lowerMantleTemperatures[cellIndex];
        cell.mantleMeltFraction = computeMantleMeltFraction(nextUpperTemperature);
        cell.surfaceTemperatureKelvin = skinSolution.surfaceTemperatureKelvin;
        cell.geothermalHeatFluxWattsPerSquareMeter = skinSolution.geothermalHeatFluxWattsPerSquareMeter;
        cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = scratch.coreFluxes[cellIndex];
        cell.absorbedSolarFluxWattsPerSquareMeter = scratch.absorbedSolarFluxes[cellIndex];
        cell.outgoingLongwaveFluxWattsPerSquareMeter = skinSolution.outgoingLongwaveFluxWattsPerSquareMeter;
        cell.thermalLithosphereThicknessMeters =
            computeThermalLithosphereThicknessMeters(nextUpperTemperature, skinSolution.surfaceTemperatureKelvin,
                                                     skinSolution.geothermalHeatFluxWattsPerSquareMeter);
    }

    state.core.coreEnthalpyJoules = nextCoreEnthalpyJoules;
    state.core.coreMantleBoundaryTemperatureKelvin = nextCoreTemperatureKelvin;
    state.core.innerCoreRadiusMeters = nextInnerCoreRadiusMeters;
    state.core.innerCoreMassKilograms = nextInnerCoreMassKilograms;

    state.ledger = nextLedger;
    state.elapsedSeconds = exactEndElapsedSeconds;
    ++state.completedSubstepCount;

    commitMantleConvectionVelocityField(state, scratch.convectionWorkspace, hasActiveConvectionFlow);

    state.meanMantleMeltFraction = stepMeltFractionAreaSum / grid.totalSurfaceAreaSquareMeters;
    state.isMagmaOceanLockedUp = state.meanMantleMeltFraction <= magmaOceanRheologicalLockupMeltFraction;
    const double elapsedYears = state.elapsedSeconds / chronology::secondsPerJulianYear;
    if (state.isMagmaOceanLockedUp && !state.magmaOceanLockupAgeYears.has_value()) {
        state.magmaOceanLockupAgeYears = elapsedYears;
    }
    if (state.core.innerCoreRadiusMeters > 0.0 && !state.innerCoreNucleationAgeYears.has_value()) {
        state.innerCoreNucleationAgeYears = elapsedYears;
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
