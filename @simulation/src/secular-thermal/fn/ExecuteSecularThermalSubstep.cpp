#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/AssembleCandidateThermalCells.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"
#include "secular-thermal/fn/UpdateSecularEnergyLedger.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"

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
        !std::isfinite(state.elapsedSeconds) || !(exactEndElapsedSeconds > state.elapsedSeconds) ||
        !std::isfinite(state.configuration.surfaceGravityMetersPerSecondSquared) ||
        state.configuration.surfaceGravityMetersPerSecondSquared < 0.0) {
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
    CandidateThermalAggregation aggregation{};
    if (!assembleCandidateThermalCells(state, totalRadiogenicEnergyPerSquareMeter, stepDeltaSeconds, scratch,
                                       aggregation)) {
        return false;
    }

    const double stepStoredEnergyChangeJoules =
        aggregation.stepMantleAndSkinEnergyChangeJoules + (nextCoreEnthalpyJoules - state.core.coreEnthalpyJoules);
    const double candidateTotalStoredEnergyJoules =
        aggregation.candidateMantleAndSkinEnergyJoules + nextCoreEnthalpyJoules;
    SecularThermalEnergyLedger nextLedger{};
    if (!tryAdvanceSecularSubstepLedger(state.ledger, candidateTotalStoredEnergyJoules, stepStoredEnergyChangeJoules,
                                        aggregation.stepRadiogenicEnergyJoules,
                                        aggregation.stepSolarAbsorbedEnergyJoules, aggregation.stepRadiatedEnergyJoules,
                                        stepCoreTransferredEnergyJoules, nextLedger)) {
        return false;
    }

    bool hasActiveConvectionFlow = false;
    if (!evaluateCandidateMantleConvectionPotential(grid, state.configuration, scratch.upperMantleTemperatures,
                                                    scratch.lowerMantleTemperatures, scratch.startConvectionPotentials,
                                                    scratch.convectionWorkspace, hasActiveConvectionFlow)) {
        return false;
    }

    // 5. Reconstruct candidate convection velocities, segment plates, couple same-segmentation crust forcings into the
    // rigid-plate Euler torque balance, and advance chemical crust evolution within the BSE silicate shell atomically.
    double nextRootMeanSquareMantleSpeed = 0.0;
    double nextMaximumMantleSpeed = 0.0;
    reconstructMantleConvectionVelocityField(grid, scratch.convectionWorkspace, hasActiveConvectionFlow,
                                             scratch.candidateCells, nextRootMeanSquareMantleSpeed,
                                             nextMaximumMantleSpeed);
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;
    const double nextMeanMantleMeltFraction = aggregation.stepMeltFractionAreaSum * inverseTotalArea;
    const double nextMeanMantlePotentialTemperature = aggregation.stepUpperMantleTemperatureAreaSum * inverseTotalArea;
    const bool nextIsMagmaOceanLockedUp = nextMeanMantleMeltFraction <= magmaOceanRheologicalLockupMeltFraction;
    const double nextElapsedYears = exactEndElapsedSeconds / chronology::secondsPerJulianYear;
    const bool enableCrust = state.configuration.enableTectonicPlates && state.configuration.enableCrustEvolution;
    scratch.candidateTectonicPlates = state.tectonicPlates;
    if (!std::isfinite(nextRootMeanSquareMantleSpeed) || !std::isfinite(nextMaximumMantleSpeed) ||
        !tectonicPlates::advanceTectonicPlatePlanetState(
            grid, scratch.candidateCells, nextMeanMantlePotentialTemperature,
            state.configuration.surfaceGravityMetersPerSecondSquared, nextIsMagmaOceanLockedUp,
            state.configuration.enableTectonicPlates, stepDeltaSeconds, nextElapsedYears,
            scratch.candidateTectonicPlates)) {
        return false;
    }
    scratch.candidateCrust = state.crust;
    if (enableCrust && nextIsMagmaOceanLockedUp && scratch.candidateTectonicPlates.activePlateCount >= 2U) {
        crustEvolution::evaluateCrustBoundaryRolesAndSlabPull(
            grid, scratch.candidateCells, scratch.candidateTectonicPlates,
            state.configuration.surfaceGravityMetersPerSecondSquared, true, scratch.candidateCrust);
        crustEvolution::fillPlateEdgeCrustForcings(grid, scratch.candidateTectonicPlates, scratch.candidateCrust, true,
                                                   scratch.edgeCrustForcings);
        if (!tectonicPlates::solvePlateEulerMotionAndBoundaries(
                grid, scratch.candidateCells, state.configuration.surfaceGravityMetersPerSecondSquared,
                scratch.candidateTectonicPlates, scratch.edgeCrustForcings)) {
            return false;
        }
    }
    if (!crustEvolution::advanceCrustEvolutionPlanetState(
            grid, scratch.candidateCells, scratch.candidateTectonicPlates, nextMeanMantlePotentialTemperature,
            state.configuration.surfaceGravityMetersPerSecondSquared, nextIsMagmaOceanLockedUp, enableCrust,
            stepDeltaSeconds, exactEndElapsedSeconds, scratch.candidateCrust)) {
        return false;
    }

    // 6. Non-failing atomic commit of validated thermal, core, ledger, convection, tectonic, and crust state.
    state.cells.swap(scratch.candidateCells);
    std::swap(state.tectonicPlates, scratch.candidateTectonicPlates);
    std::swap(state.crust, scratch.candidateCrust);
    state.core.coreEnthalpyJoules = nextCoreEnthalpyJoules;
    state.core.coreMantleBoundaryTemperatureKelvin = nextCoreTemperatureKelvin;
    state.core.innerCoreRadiusMeters = nextInnerCoreRadiusMeters;
    state.core.innerCoreMassKilograms = nextInnerCoreMassKilograms;
    state.ledger = nextLedger;
    state.elapsedSeconds = exactEndElapsedSeconds;
    ++state.completedSubstepCount;
    state.rootMeanSquareMantleSpeedMetersPerSecond = nextRootMeanSquareMantleSpeed;
    state.maximumMantleSpeedMetersPerSecond = nextMaximumMantleSpeed;
    if (!hasActiveConvectionFlow) {
        state.maximumMantleUpwellingVelocityMetersPerSecond = 0.0;
        state.maximumMantleDownwellingVelocityMetersPerSecond = 0.0;
        state.upwellingAreaFraction = 0.0;
        state.activePlumeCount = 0U;
    }
    state.meanMantleMeltFraction = nextMeanMantleMeltFraction;
    state.meanMantlePotentialTemperatureKelvin = nextMeanMantlePotentialTemperature;
    state.isMagmaOceanLockedUp = nextIsMagmaOceanLockedUp;
    if (state.isMagmaOceanLockedUp && !state.magmaOceanLockupAgeYears) {
        state.magmaOceanLockupAgeYears = nextElapsedYears;
    }
    if (state.core.innerCoreRadiusMeters > 0.0 && !state.innerCoreNucleationAgeYears) {
        state.innerCoreNucleationAgeYears = nextElapsedYears;
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
